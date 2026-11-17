// tests/algebraic/rsqrt.rs

//! `rsqrt`: the correctly rounded reciprocal square root.
//!
//! The expected bit patterns for irrational results were computed in
//! exact integer arithmetic during planning and re-checked through the
//! oracle in this step; none came from the implementation.

use elementa::f64::rsqrt;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn rsqrt_zeros_give_signed_infinities() {
    assert_bits(rsqrt(0.0), f64::INFINITY.to_bits());
    // IEEE 9.2.1: rSqrt(-0) is -inf, not a NaN.
    assert_bits(rsqrt(-0.0), f64::NEG_INFINITY.to_bits());
}

#[test]
fn rsqrt_of_positive_infinity_is_positive_zero() {
    assert_bits(rsqrt(f64::INFINITY), 0);
}

#[test]
fn rsqrt_negative_inputs_are_nan() {
    assert_bits(rsqrt(f64::NEG_INFINITY), 0x7FF8_0000_0000_0000);
    assert_bits(rsqrt(-1.0), 0x7FF8_0000_0000_0000);
    assert_bits(
        rsqrt(f64::from_bits(0x8000_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn rsqrt_nan_inputs_are_canonicalized() {
    assert_bits(
        rsqrt(f64::from_bits(0x7FF8_0000_0000_BEEF)),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        rsqrt(f64::from_bits(0xFFF8_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn rsqrt_powers_of_four_are_exact() {
    assert_bits(rsqrt(1.0), 1.0f64.to_bits());
    assert_bits(rsqrt(4.0), 0.5f64.to_bits());
    assert_bits(rsqrt(0.25), 2.0f64.to_bits());
}

#[test]
fn rsqrt_of_two_needs_the_sticky_flag() {
    // Guard bit set and the kept significand even: a dropped sticky flag
    // would let ties-to-even round down.
    assert_bits(rsqrt(2.0), 0x3FE6_A09E_667F_3BCD);
}

#[test]
fn rsqrt_rounds_both_ways() {
    assert_bits(rsqrt(10.0), 0x3FD4_3D13_6248_490F); // guard set, kept even
    assert_bits(rsqrt(5.0), 0x3FDC_9F25_C5BF_EDD9); // guard clear, kept odd
}

#[test]
fn rsqrt_handles_negative_odd_exponents() {
    // 0.5 = 2^52 * 2^-53: the exponent is negative and odd, so the
    // significand doubles before the division; the result is sqrt(2).
    assert_bits(rsqrt(0.5), 0x3FF6_A09E_667F_3BCD);
}

#[test]
fn rsqrt_subnormal_inputs_are_correct() {
    // 1/sqrt(2^-1074) = 2^537 exactly.
    assert_bits(rsqrt(f64::from_bits(1)), 0x6180_0000_0000_0000);
    // 2^-1073: the odd-exponent path through a subnormal.
    assert_bits(rsqrt(f64::from_bits(2)), 0x6176_A09E_667F_3BCD);
}

#[test]
fn rsqrt_at_the_ends_of_the_range() {
    // 1/sqrt(2^-1022) = 2^511 exactly.
    assert_bits(rsqrt(f64::MIN_POSITIVE), 0x5FE0_0000_0000_0000);
    // 1/sqrt(MAX) is just above 2^-512 and rounds to it.
    assert_bits(rsqrt(f64::MAX), 0x1FF0_0000_0000_0000);
}

#[test]
fn rsqrt_near_midpoint_straddle_rounds_both_ways() {
    // From m = 2^53 + 3, j = -80: the two doubles bracketing 2^160/m^2.
    // The function decreases, so the lower input rounds up and the upper
    // one rounds down.
    assert_bits(
        rsqrt(f64::from_bits(0x434F_FFFF_FFFF_FFFA)),
        0x3E40_0000_0000_0002,
    );
    assert_bits(
        rsqrt(f64::from_bits(0x434F_FFFF_FFFF_FFFC)),
        0x3E40_0000_0000_0001,
    );
}
