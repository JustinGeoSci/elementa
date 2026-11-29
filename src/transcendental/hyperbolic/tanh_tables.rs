// src/transcendental/hyperbolic/tanh_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: tanh x = (e^(2x) - 1)/(e^(2x) + 1) and
// 1 - tanh x = 2/(e^(2x) + 1) (from the definition, IEEE 754-2019 Table 9.1
// (continued) p. 60), and the series tanh x = x - x^3/3 + 2x^5/15 - ...
// Do not edit by hand.

#![allow(clippy::unreadable_literal)]

/// For |x| below this, tanh x rounds to x (refined against that predicate at
/// 400 bits; about cbrt(3) 2^(-80/3)). One double above tanh.wc's range start:
/// the range's first input itself still rounds to x.
pub(crate) const X_TINY_T: f64 = f64::from_bits(0x3E4D12ED0AF1A280);
/// The smallest double whose tanh rounds to 1 (refined at 400 bits; about
/// 27.5 ln 2, and exactly half of the hyperbolic table's `X_DROP`). From here
/// up the result is +-1.
pub(crate) const X_SAT: f64 = f64::from_bits(0x40330FC1931F09CA);
