// src/transcendental/power/pow_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: x^y = e^(y ln x) for x > 0 (IEEE 754-2019 Table 9.1 p. 59 and
// 9.2.1 pp. 61-64; N3220 7.12.7.5 p. 257 and F.10.4.5 p. 530); the rounding
// boundaries are IEEE 754-2019 4.3.1; the boundary-case bounds are Lauter and
// Lefevre, IEEE Trans. Computers 58(2), 2009, Lemmas 4.3 and 4.4, p. 205.
// Do not edit by hand.

#![allow(clippy::unreadable_literal)]

/// The margin the thresholds keep from the true boundaries, in t = y ln x:
/// 2^-40. It covers the fast path's whole error in t's head (`pow.rs`
/// asserts the sum of its terms against it).
pub(crate) const T_MARGIN: f64 = f64::from_bits(0x3D70000000000000);

/// Above this t the result is +inf: the smallest double with
/// `T_OVF` - `T_MARGIN` > ln(2^1024 (1 - 2^-54)), the overflow threshold.
pub(crate) const T_OVF: f64 = f64::from_bits(0x40862E42FEFA39F8);

/// Below this t the result is +0: the largest double with
/// `T_ZERO` + `T_MARGIN` < ln(2^-1075), half the least subnormal.
pub(crate) const T_ZERO: f64 = f64::from_bits(0xC0874910D52D305A);

/// The largest k for which x^(n 2^-k) (n odd, x not a power of two) can be
/// a double or a midpoint: 5 (Lauter and Lefevre, Lemma 4.3).
pub(crate) const LL_MAX_ROOT_LOG2: u32 = 5;

/// The largest odd n in such a y = n 2^-k: 34 bounds it (Lemma 4.3); for
/// y < 0 no such result exists (Lemma 4.4).
pub(crate) const LL_MAX_N: i64 = 34;

/// The largest k for which (2^E)^(n 2^-k) can be an integer power of two,
/// 0 < |E| <= 1074 < 2^11: 10.
pub(crate) const MAX_POW2_ROOT_LOG2: u32 = 10;

/// The deepest published pairs (x bits, y bits, correctly rounded result
/// bits): the data file's first five, with runs of 102, 103, 149, and 153
/// identical bits after the rounding bit after the first.
#[cfg(test)]
pub(crate) static POW_DEEP: [(u64, u64, u64); 5] = [
    (0x431C4269C893FD34, 0x3FD4000000000000, 0x40ED79CA618B9632),
    (0x3FEFFFFFFFFFFFFC, 0x3FDFFFFFFFFFFFFF, 0x3FEFFFFFFFFFFFFE),
    (0x3FEFFFFFFFFFFFFC, 0xBFDFFFFFFFFFFFFD, 0x3FF0000000000001),
    (0x3FEFFFFFFFFFFFF0, 0xBFCFFFFFFFFFFFF6, 0x3FF0000000000002),
    (0x3FEFFFFFFFFFFFF8, 0xBFCFFFFFFFFFFFFB, 0x3FF0000000000001),
];
