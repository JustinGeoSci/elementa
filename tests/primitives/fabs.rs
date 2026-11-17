// tests/primitives/fabs.rs

//! `fabs`: the sign bit cleared, NaN payloads kept.

use elementa::f64::fabs;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn fabs_zeros_are_positive_zero() {
    assert_bits(fabs(0.0), 0);
    assert_bits(fabs(-0.0), 0);
}

#[test]
fn fabs_infinities_are_positive_infinity() {
    assert_bits(fabs(f64::NEG_INFINITY), f64::INFINITY.to_bits());
    assert_bits(fabs(f64::INFINITY), f64::INFINITY.to_bits());
}

#[test]
fn fabs_clears_the_sign_of_finite_values() {
    assert_bits(fabs(f64::from_bits(0x8000_0000_0000_0001)), 1);
    assert_bits(fabs(-2.5), 2.5f64.to_bits());
    assert_bits(fabs(-f64::MAX), f64::MAX.to_bits());
}

#[test]
fn fabs_keeps_nan_payloads() {
    // A sign-bit operation: the payload survives and only the sign clears.
    assert_bits(
        fabs(f64::from_bits(0xFFFD_EAD0_0000_0001)),
        0x7FFD_EAD0_0000_0001,
    );
    assert_bits(
        fabs(f64::from_bits(0x7FF0_0000_0000_BEEF)),
        0x7FF0_0000_0000_BEEF,
    );
}
