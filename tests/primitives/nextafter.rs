// tests/primitives/nextafter.rs

//! `nextafter`: one step toward the second argument, exact; equal operands
//! return the second one.

use elementa::f64::nextafter;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn nan_in_either_argument_is_canonicalized() {
    assert_bits(
        nextafter(f64::from_bits(0x7FF8_0000_0000_BEEF), 1.0),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        nextafter(1.0, f64::from_bits(0xFFF0_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn equal_zeros_return_the_second_operand() {
    // +0 and −0 compare equal, and equal operands return y, so the sign of
    // the result is y's. This is how the zero crossing is reachable.
    assert_bits(nextafter(0.0, -0.0), 0x8000_0000_0000_0000);
    assert_bits(nextafter(-0.0, 0.0), 0x0000_0000_0000_0000);
}

#[test]
fn equal_values_return_the_second_operand() {
    assert_bits(nextafter(1.0, 1.0), 1.0f64.to_bits());
}

#[test]
fn steps_up_toward_a_larger_value() {
    assert_bits(nextafter(1.0, 2.0), 0x3FF0_0000_0000_0001);
}

#[test]
fn steps_down_toward_a_smaller_value() {
    assert_bits(nextafter(1.0, 0.0), 0x3FEF_FFFF_FFFF_FFFF);
}

#[test]
fn steps_from_zero_leave_in_the_direction_of_y() {
    assert_bits(nextafter(0.0, 1.0), 0x0000_0000_0000_0001);
    assert_bits(nextafter(0.0, -1.0), 0x8000_0000_0000_0001);
}

#[test]
fn the_largest_finite_steps_to_infinity_toward_y() {
    assert_bits(nextafter(f64::MAX, f64::INFINITY), f64::INFINITY.to_bits());
}

#[test]
fn infinity_steps_back_to_the_largest_finite() {
    assert_bits(nextafter(f64::INFINITY, 0.0), f64::MAX.to_bits());
    assert_bits(nextafter(f64::NEG_INFINITY, 0.0), f64::MIN.to_bits());
}

#[test]
fn negative_values_step_toward_zero_when_y_is_above() {
    assert_bits(nextafter(-1.0, 0.0), 0xBFEF_FFFF_FFFF_FFFF);
}
