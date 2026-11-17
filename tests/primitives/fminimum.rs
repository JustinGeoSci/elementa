// tests/primitives/fminimum.rs

//! `fminimum`: the smaller value, propagating NaN.

use elementa::f64::fminimum;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn fminimum_any_nan_is_canonicalized() {
    assert_bits(
        fminimum(f64::from_bits(0x7FF8_0000_0000_BEEF), 1.0),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        fminimum(1.0, f64::from_bits(0xFFF8_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        fminimum(f64::from_bits(0x7FF0_0000_0000_0001), 1.0),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        fminimum(
            f64::from_bits(0x7FF8_0000_0000_0001),
            f64::from_bits(0xFFF8_0000_0000_0001),
        ),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        fminimum(f64::NEG_INFINITY, f64::from_bits(0x7FF8_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn fminimum_orders_negative_zero_below_positive_zero() {
    assert_bits(fminimum(0.0, -0.0), 0x8000_0000_0000_0000);
    assert_bits(fminimum(-0.0, 0.0), 0x8000_0000_0000_0000);
}

#[test]
fn fminimum_agrees_with_the_number_rule_on_numbers() {
    assert_bits(fminimum(1.5, -2.5), (-2.5f64).to_bits());
    assert_bits(
        fminimum(f64::NEG_INFINITY, -1.0),
        f64::NEG_INFINITY.to_bits(),
    );
    assert_bits(
        fminimum(f64::from_bits(0x8000_0000_0000_0001), 0.0),
        0x8000_0000_0000_0001,
    );
    assert_bits(fminimum(2.0, 2.0), 2.0f64.to_bits());
}

#[test]
fn fminimum_returns_the_smaller_operand_in_either_position() {
    assert_bits(fminimum(2.0, 1.0), 1.0f64.to_bits());
    assert_bits(fminimum(1.0, 2.0), 1.0f64.to_bits());
    assert_bits(fminimum(f64::from_bits(1), -3.0), (-3.0f64).to_bits());
}
