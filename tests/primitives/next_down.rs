// tests/primitives/next_down.rs

//! `next_down`: the greatest value less than the argument, exact; the
//! mirror image of `next_up`.

use elementa::f64::next_down;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn nan_is_canonicalized_with_a_positive_sign() {
    // The mirror construction must not leave a negated NaN behind.
    assert_bits(
        next_down(f64::from_bits(0x7FF4_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn negative_infinity_is_its_own_predecessor() {
    assert_bits(next_down(f64::NEG_INFINITY), f64::NEG_INFINITY.to_bits());
}

#[test]
fn positive_infinity_steps_to_the_largest_finite() {
    assert_bits(next_down(f64::INFINITY), f64::MAX.to_bits());
}

#[test]
fn both_zeros_step_to_the_negative_subnormal_of_least_magnitude() {
    assert_bits(next_down(0.0), 0x8000_0000_0000_0001);
    assert_bits(next_down(-0.0), 0x8000_0000_0000_0001);
}

#[test]
fn the_smallest_positive_subnormal_steps_to_positive_zero() {
    assert_bits(
        next_down(f64::from_bits(0x0000_0000_0000_0001)),
        0x0000_0000_0000_0000,
    );
}

#[test]
fn positive_values_step_toward_zero() {
    assert_bits(next_down(1.0), 0x3FEF_FFFF_FFFF_FFFF);
}

#[test]
fn negative_values_step_away_from_zero() {
    assert_bits(next_down(-1.0), 0xBFF0_0000_0000_0001);
}

#[test]
fn the_smallest_normal_steps_to_the_largest_subnormal() {
    assert_bits(
        next_down(f64::from_bits(0x0010_0000_0000_0000)),
        0x000F_FFFF_FFFF_FFFF,
    );
}
