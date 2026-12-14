// src/transcendental/hyperbolic/acosh_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: acosh x = log(x + sqrt(x^2 - 1)) = log1p(d + sqrt(d(d + 2))),
// d = x - 1; acosh x = log x + ln 2 - 1/(4x^2) - R, 0 < R < 1/(4x^4)
// (IEEE 754-2019 Table 9.1 (continued) p. 60; N3220 F.10.2.1 p. 526).
// Do not edit by hand.

#![allow(clippy::unreadable_literal)]

#[cfg(test)]
use crate::arith::wide::Wide;

/// The fast path's switch to acosh x = log x + ln 2 - 1/(4x^2) - R: 2^28,
/// where R < 2^-114, the kept term is at most 2^-58, and below it
/// d(d + 2) < 2^57 stays in the double-double root's range.
pub(crate) const A_BIG: f64 = f64::from_bits(0x41B0000000000000);

/// Reference arguments for `acosh`'s accurate path: 1 + 2^-30, 3 and 2^600
/// (t below and above the log1p switch; v far outside the double range).
#[cfg(test)]
pub(crate) static ACOSH_REF_ARGS: [f64; 3] = [
    f64::from_bits(0x3FF0000000400000),
    f64::from_bits(0x4008000000000000),
    f64::from_bits(0x6570000000000000),
];

/// acosh at `ACOSH_REF_ARGS`: mpmath at 400 bits, rounded to nearest at 192.
#[cfg(test)]
pub(crate) static ACOSH_REF_VALUES: [Wide; 3] = [
    Wide {
        sign: false,
        limbs: [0xB504F333BD8768C8, 0x91D7067D14F902AF, 0xA37240FC7F4B135B],
        exp: -15,
    },
    Wide {
        sign: false,
        limbs: [0xE1A1B30BCEA13660, 0xD8F99E8DD2518A53, 0xCD3BA807F85DAE5E],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xD04A6D2265C80A52, 0x267BC84FF0A2B290, 0xB7BD8C52A18441D8],
        exp: 8,
    },
];
