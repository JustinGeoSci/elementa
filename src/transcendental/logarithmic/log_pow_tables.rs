// src/transcendental/logarithmic/log_pow_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: log x = e ln 2 - log r_j + log1p(z), z = m r_j - 1 (IEEE 754-2019
// Table 9.1, p. 59); log1p(z) = sum_{k>=1} (-1)^(k+1) z^k / k, the remainder
// bounded by the bound checker's series route.
// Do not edit by hand.

#![allow(clippy::unreadable_literal, clippy::excessive_precision)]

/// The fast log for pow's series past its four double-double terms: the
/// nearest doubles to (-1)^(k+1)/k for k = 5..11, the coefficients of z^5
/// through z^11 (each within 2^-53 relative of its value).
pub(crate) static LOG_POW_TAIL: [f64; 7] = [
    f64::from_bits(0x3FC999999999999A),
    f64::from_bits(0xBFC5555555555555),
    f64::from_bits(0x3FC2492492492492),
    f64::from_bits(0xBFC0000000000000),
    f64::from_bits(0x3FBC71C71C71C71C),
    f64::from_bits(0xBFB999999999999A),
    f64::from_bits(0x3FB745D1745D1746),
];

/// The `log_pow_fast` claim: 2^-86 absolute over |z| <= 2^-7, for the
/// degree-11 polynomial z - z^2/2 + z^3 (1/3 as a double-double) - z^4/4 +
/// the sum of cₖ zᵏ with the coefficients above.
pub(crate) const LOG_POW_FAST_POLY_BOUND: f64 = f64::from_bits(0x3A90000000000000);
