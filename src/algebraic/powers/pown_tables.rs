// src/algebraic/powers/pown_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: x^n by repeated multiplication (IEEE 754-2019 Table 9.1
// p. 59, pown), at 4,096 bits, confirmed at 8,192, rounded to nearest
// with ties to even.
// Do not edit by hand.

/// Reference values for the self-checks: (x's bits, n, xⁿ's bits), each
/// the correct rounding of the exact power. The two worst cases are
/// Kornerup et al.'s n = 458 case (section 2, p. 4:5) and the Handbook's
/// n = 952 case (section 12.5.2, p. 458).
#[cfg(test)]
pub(super) static POWN_REFERENCE: [(u64, i64, u64); 7] = [
    // Table I's worst case: x^458 just above a midpoint, run 61
    (0x3ff0_f38c_faac_b71a, 458, 0x4251_f0b0_876b_a026),
    // the same significand two binades down
    (0x3fd0_f38c_faac_b71a, 458, 0x0911_f0b0_876b_a026),
    // Table 12.17's worst case: x^952 just above a midpoint, run 63
    (0x3ff5_c692_02d4_6821, 952, 0x5a63_b993_e08a_ad27),
    // the same significand one binade down
    (0x3fe5_c692_02d4_6821, 952, 0x1ee3_b993_e08a_ad27),
    // a subnormal result
    (0x2a10_f38c_faac_b71a, 3, 0x0000_0000_0130_6f55),
    // a negative n beyond the exact reach
    (0x3ff0_0000_0000_0001, -100, 0x3fef_ffff_ffff_ff38),
    // a negative n beyond the reach, far from 1
    (0x3ff8_0000_0000_0001, -500, 0x2da6_ec64_7799_3f39),
];
