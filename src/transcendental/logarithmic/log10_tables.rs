// src/transcendental/logarithmic/log10_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: log10 x = e log10(2) + log10(e) (-log r_j + log1p z), from
// log's reduction and log10 x = (log x)/ln 10 (log10 is IEEE 754-2019
// Table 9.1 p. 59, and N3220 7.12.6.12 with F.10.3.12, p. 528). The
// exact cases log10(10^k) = k are the only rational values, by unique
// factorization: log10 x = p/q gives x^q = 2^p 5^p, so x = 10^m.
// Do not edit by hand.

#![allow(clippy::unreadable_literal, clippy::excessive_precision)]

use crate::arith::wide::Wide;

/// log10(2) to 42 significant bits (e * `L10_HI` is exact for
/// |e| < 2^11, and |e| <= 1076), and the rest: HI + LO is within
/// 2^-97 of log10(2).
pub(crate) const L10_HI: f64 = f64::from_bits(0x3FD34413509F7800);
pub(crate) const L10_LO: f64 = f64::from_bits(0x3D1FEF311F12B358);

/// log10(e) as a double-double: the pair is within 2^-106 relative.
pub(crate) const LOG10E_HI: f64 = f64::from_bits(0x3FDBCB7B1526E50E);
pub(crate) const LOG10E_LO: f64 = f64::from_bits(0x3C695355BAAAFAD3);

/// log10(2) at two 192-bit words (~384 bits), so the accurate path's
/// constant error times |e| <= 1076 stays below 2^-370.
pub(crate) const L10_WIDE_HI: Wide = Wide {
    sign: false,
    limbs: [0x9A209A84FBCFF798, 0x8F8959AC0B7C9178, 0x26AD30C543D1F34A],
    exp: -2,
};
pub(crate) const L10_WIDE_LO: Wide = Wide {
    sign: true,
    limbs: [0xEB4321B290673869, 0xAF2BA4FCDCC0A85E, 0xC3468719971C85DB],
    exp: -195,
};

/// log10(e) at 192 bits, rounded to nearest: within 2^-192 relative.
pub(crate) const LOG10E_WIDE: Wide = Wide {
    sign: false,
    limbs: [0xDE5BD8A937287195, 0x355BAAAFAD33DC32, 0x3EE3460245C9A202],
    exp: -2,
};

/// The 10^k interception's lookup: unbiased exponent -> k, or -1.
/// 10^k has exponent floor(k log2 10), exact from the integer's bit
/// length; k = 0 is absent because log10(1) is a special value. The
/// doubles themselves are `exp10_tables::TEN_POW`, the one copy.
pub(crate) static EXP_TO_K: [i8; 74] = [
    -1, -1, -1, 1, -1, -1, 2, -1, -1, 3, -1, -1, -1, 4, -1, -1, 5, -1, -1, 6, -1, -1, -1, 7, -1,
    -1, 8, -1, -1, 9, -1, -1, -1, 10, -1, -1, 11, -1, -1, 12, -1, -1, -1, 13, -1, -1, 14, -1, -1,
    15, -1, -1, -1, 16, -1, -1, 17, -1, -1, 18, -1, -1, -1, 19, -1, -1, 20, -1, -1, 21, -1, -1, -1,
    22,
];

#[cfg(test)]
/// Four 192-bit reference values of log10 x, rounded to nearest
/// (within 2^-191 relative), one at each extreme of |e|: the accurate
/// path's self-checks compare against these to 2^-170.
#[cfg(test)]
pub(crate) static LOG10_REFERENCE: [(u64, Wide); 4] = [
    (
        0x0000000000000001,
        Wide {
            sign: true,
            limbs: [0xA1A732107A1B9F2F, 0x828B8E8CF20C2692, 0x8490A5A6E5A1B3AB],
            exp: 8,
        },
    ),
    (
        0x7FEFFFFFFFFFFFFF,
        Wide {
            sign: false,
            limbs: [0x9A209A84FBCFF796, 0xD2D1A8599D2BA75A, 0xDD3091ACA5B881EB],
            exp: 8,
        },
    ),
    (
        0x4008000000000000,
        Wide {
            sign: false,
            limbs: [0xF4493CB27EAFE846, 0x181A1D410D120EC7, 0x08AE35660DB7DC2C],
            exp: -2,
        },
    ),
    (
        0x3FF0000100000000,
        Wide {
            sign: false,
            limbs: [0xDE5BD1B658AD4676, 0x061CD853E796BC2C, 0x60D8B357006A3FED],
            exp: -22,
        },
    ),
];
