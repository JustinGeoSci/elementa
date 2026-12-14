// src/transcendental/logarithmic/log2p1_log10p1_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: log2p1(x) = log2(1 + x), log10p1(x) = log10(1 + x) (IEEE 754-2019
// Table 9.1 p. 59; N3220 F.10.3.16 p. 529 and F.10.3.13 p. 528); the rounding
// boundaries are IEEE 754-2019 4.3.1. K0 is decided against its defining
// predicate at every k. Do not edit by hand.

#![allow(clippy::unreadable_literal)]

#[cfg(test)]
use crate::arith::wide::Wide;

/// Below this magnitude every input takes the accurate path: 2^-960.
/// The fast path's exact products then stay above `two_product`'s 2^-969
/// floor, and every subnormal result lies below it.
pub(crate) const X_SCALE: f64 = f64::from_bits(0x03F0000000000000);

/// log2p1's interception: x = 2^k with k >= K0 = 49 returns k. K0 is the
/// smallest k with RN(log2(1 + 2^k)) = k, decided at every k from 1 to
/// 1023; the predicate holds at every k from K0 on.
pub(crate) const LOG2P1_X_K0: f64 = f64::from_bits(0x4300000000000000);

/// Reference arguments for the accurate paths: 2^-10 (the small branch),
/// -0.625, 2.5 and 2^600 (the general branch; none is an exact case).
#[cfg(test)]
pub(crate) static LOG2P1_REF_ARGS: [f64; 4] = [
    f64::from_bits(0x3F50000000000000),
    f64::from_bits(0xBFE4000000000000),
    f64::from_bits(0x4004000000000000),
    f64::from_bits(0x6570000000000000),
];

/// log2p1 at `LOG2P1_REF_ARGS`: mpmath at 400 bits, rounded to nearest at 192.
#[cfg(test)]
pub(crate) static LOG2P1_REF_VALUES: [Wide; 4] = [
    Wide {
        sign: false,
        limbs: [0xB89329BA1FA2A0FD, 0x4FCA1C931BD6E6D5, 0xD769E9CBF9AFEC63],
        exp: -10,
    },
    Wide {
        sign: true,
        limbs: [0xB51FF2E30214BC30, 0x2FFA76FAFCBA2917, 0x6D860CAE2ED327E0],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xE75767F54042CD99, 0x956481D209F2D423, 0x9C6352A400B8B3E5],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9600000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: 9,
    },
];

/// The same reference arguments for log10p1.
#[cfg(test)]
pub(crate) static LOG10P1_REF_ARGS: [f64; 4] = [
    f64::from_bits(0x3F50000000000000),
    f64::from_bits(0xBFE4000000000000),
    f64::from_bits(0x4004000000000000),
    f64::from_bits(0x6570000000000000),
];

/// log10p1 at `LOG10P1_REF_ARGS`: mpmath at 400 bits, rounded to nearest at 192.
#[cfg(test)]
pub(crate) static LOG10P1_REF_VALUES: [Wide; 4] = [
    Wide {
        sign: false,
        limbs: [0xDE4011CF2DAAFF31, 0xBA0324530EDAA03E, 0xF860837F66C35A6A],
        exp: -12,
    },
    Wide {
        sign: true,
        limbs: [0xDA1892DC74BFFE83, 0x9681EFC31563A5A1, 0x6B595CE9BDBDFDB1],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x8B480B194879FD7F, 0x216B4BD2003F5A1D, 0xED3CB6C6985DCF70],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xB49E3513D717B626, 0xC834F5159D75FA78, 0xCD52F5272B7A091A],
        exp: 7,
    },
];
