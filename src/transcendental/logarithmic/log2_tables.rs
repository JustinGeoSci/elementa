// src/transcendental/logarithmic/log2_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: log2 x = e + (-log r_j + log1p z)/ln 2, from log's reduction
// and log2 x = (log x)/ln 2 (log2 is IEEE 754-2019 Table 9.1 p. 59, and
// N3220 7.12.6.15 with F.10.3.15, p. 528). The exact cases
// log2(2^e) = e are the only rational values, by unique factorization:
// log2 x = p/q gives x^q = 2^p, so x = 2^m.
// Do not edit by hand.

#![allow(clippy::unreadable_literal, clippy::excessive_precision)]

use crate::arith::wide::Wide;

/// 1/ln 2 as a double-double: the pair is within 2^-106 relative.
pub(crate) const INVLN2_HI: f64 = f64::from_bits(0x3FF71547652B82FE);
pub(crate) const INVLN2_LO: f64 = f64::from_bits(0x3C7777D0FFDA0D24);

/// 1/ln 2 at 192 bits, rounded to nearest: within 2^-192 relative.
pub(crate) const INVLN2_WIDE: Wide = Wide {
    sign: false,
    limbs: [0xB8AA3B295C17F0BB, 0xBE87FED0691D3E88, 0xEB577AA8DD695A59],
    exp: 0,
};

#[cfg(test)]
/// Four 192-bit reference values of log2 x, rounded to nearest (within
/// 2^-191 relative): a subnormal input, MAX, a plain value, and a
/// near-1 value on the `r_j` = 1 branch. The accurate path's self-checks
/// compare against these to 2^-170.
#[cfg(test)]
pub(crate) static LOG2_REFERENCE: [(u64, Wide); 4] = [
    (
        0x0000000000000003,
        Wide {
            sign: true,
            limbs: [0x860D47FCB8C0852F, 0x0C0BFE9DBEBF2E8A, 0x45DB61832B8BB4CA],
            exp: 10,
        },
    ),
    (
        0x7FEFFFFFFFFFFFFF,
        Wide {
            sign: false,
            limbs: [0xFFFFFFFFFFFFFFFD, 0x1D57135A8FA03186, 0x622D6EFCDC41BBE0],
            exp: 9,
        },
    ),
    (
        0x4008000000000000,
        Wide {
            sign: false,
            limbs: [0xCAE00D1CFDEB43CF, 0xD00589050345D6E8, 0x9279F351D12CD820],
            exp: 0,
        },
    ),
    (
        0x3FF0000100000000,
        Wide {
            sign: false,
            limbs: [0xB8AA35640A7C33EB, 0xD4CD612078BBE9AF, 0xE78269BEEEA65C60],
            exp: -20,
        },
    ),
];
