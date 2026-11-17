// tests/primitives/fmaximum.rs

//! `fmaximum`: the larger value, propagating NaN.

use elementa::f64::fmaximum;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn fmaximum_any_nan_is_canonicalized() {
    assert_bits(
        fmaximum(f64::from_bits(0xFFF8_0000_0000_BEEF), 1.0),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        fmaximum(1.0, f64::from_bits(0x7FF0_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        fmaximum(f64::INFINITY, f64::from_bits(0x7FF8_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn fmaximum_orders_positive_zero_above_negative_zero() {
    assert_bits(fmaximum(-0.0, 0.0), 0x0000_0000_0000_0000);
    assert_bits(fmaximum(0.0, -0.0), 0x0000_0000_0000_0000);
}

#[test]
fn fmaximum_agrees_with_the_number_rule_on_numbers() {
    assert_bits(fmaximum(1.5, -2.5), 1.5f64.to_bits());
    assert_bits(fmaximum(f64::INFINITY, 1.0), f64::INFINITY.to_bits());
    assert_bits(fmaximum(f64::from_bits(1), 0.0), 0x0000_0000_0000_0001);
    assert_bits(fmaximum(-7.0, -7.0), (-7.0f64).to_bits());
}

#[test]
fn fmaximum_returns_the_larger_operand_in_either_position() {
    assert_bits(fmaximum(1.0, 2.0), 2.0f64.to_bits());
    assert_bits(fmaximum(2.0, 1.0), 2.0f64.to_bits());
    assert_bits(
        fmaximum(-3.0, f64::from_bits(0x8000_0000_0000_0001)),
        0x8000_0000_0000_0001,
    );
}
