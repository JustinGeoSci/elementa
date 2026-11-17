// tests/primitives/signum.rs

//! `signum`: 1.0 carrying x's sign bit; any NaN gives the canonical NaN.

use elementa::f64::signum;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn signum_of_zeros_follows_the_sign_bit() {
    assert_bits(signum(0.0), 1.0f64.to_bits());
    assert_bits(signum(-0.0), (-1.0f64).to_bits());
}

#[test]
fn signum_of_infinities_is_unit() {
    assert_bits(signum(f64::INFINITY), 1.0f64.to_bits());
    assert_bits(signum(f64::NEG_INFINITY), (-1.0f64).to_bits());
}

#[test]
fn signum_of_finite_values() {
    assert_bits(
        signum(f64::from_bits(0x8000_0000_0000_0001)),
        (-1.0f64).to_bits(),
    );
    assert_bits(signum(f64::MAX), 1.0f64.to_bits());
}

#[test]
fn signum_nan_inputs_are_canonicalized() {
    assert_bits(
        signum(f64::from_bits(0x7FF8_0000_0000_BEEF)),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        signum(f64::from_bits(0xFFF8_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}
