// src/transcendental/exponential/exp2m1_exp10m1_tables.rs

// Generated at 2048 bits with mpmath 1.4.1 (pure-Python backend)
// equations: exp2m1(x) = 2^x - 1, exp10m1(x) = 10^x - 1 (IEEE 754-2019
// Table 9.1 p. 59; N3220 F.10.3.5 and F.10.3.3, p. 527); the rounding
// boundaries are IEEE 754-2019 4.3.1. Every threshold is refined against
// its defining predicate. Do not edit by hand.

#![allow(clippy::unreadable_literal)]

/// Below this magnitude every input takes the accurate path: 2^-960.
/// t0 = x ln B is then at least 2^-960.53, so the fast path's exact
/// product stays above `two_product`'s 2^-969 floor.
pub(crate) const X_SCALE: f64 = f64::from_bits(0x03F0000000000000);

/// exp2m1's small-branch switch: the largest double with x ln 2 < 2^-9,
/// so RN(x `LN2_HI`) <= 2^-9, the radius of `expm1`'s small claim.
pub(crate) const EXP2M1_X_SMALL: f64 = f64::from_bits(0x3F671547652B82FE);

/// exp10m1's small-branch switch: the largest double with x ln 10 < 2^-9.
pub(crate) const EXP10M1_X_SMALL: f64 = f64::from_bits(0x3F4BCB7B1526E50E);

/// exp10m1 rounds to -1 at and below this: the largest double with
/// 10^x < 2^-54. It lies above CORE-MATH's bound -0x1.041704c068efp+4.
pub(crate) const EXP10M1_X_M1: f64 = f64::from_bits(0xC03041704C068EF0);

/// exp10m1 overflows above this: the largest double with 10^x - 1
/// below (2 - 2^-53) 2^1023. It equals exp10's own threshold.
pub(crate) const EXP10M1_X_OVF: f64 = f64::from_bits(0x40734413509F79FE);
