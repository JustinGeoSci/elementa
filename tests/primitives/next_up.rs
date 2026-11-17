// tests/primitives/next_up.rs

//! `next_up`: the least value greater than the argument, exact.

use elementa::f64::next_up;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn nan_is_canonicalized_by_next_up() {
    assert_bits(
        next_up(f64::from_bits(0xFFF8_0000_0000_BEEF)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn positive_infinity_is_its_own_successor() {
    assert_bits(next_up(f64::INFINITY), f64::INFINITY.to_bits());
}

#[test]
fn negative_infinity_steps_to_the_most_negative_finite() {
    assert_bits(next_up(f64::NEG_INFINITY), f64::MIN.to_bits());
}

#[test]
fn both_zeros_step_to_the_smallest_positive_subnormal() {
    assert_bits(next_up(0.0), 0x0000_0000_0000_0001);
    assert_bits(next_up(-0.0), 0x0000_0000_0000_0001);
}

#[test]
fn the_negative_subnormal_of_least_magnitude_steps_to_negative_zero() {
    assert_bits(
        next_up(f64::from_bits(0x8000_0000_0000_0001)),
        0x8000_0000_0000_0000,
    );
}

#[test]
fn the_largest_finite_steps_to_infinity() {
    assert_bits(next_up(f64::MAX), f64::INFINITY.to_bits());
}

#[test]
fn positive_values_step_up_by_one_pattern() {
    assert_bits(next_up(1.0), 0x3FF0_0000_0000_0001);
}

#[test]
fn negative_values_step_toward_zero() {
    assert_bits(next_up(-1.0), 0xBFEF_FFFF_FFFF_FFFF);
}

#[test]
fn the_subnormal_boundary_is_seamless() {
    // The largest subnormal steps to the smallest normal: the carry out of
    // the fraction lands in the exponent field by construction.
    assert_bits(
        next_up(f64::from_bits(0x000F_FFFF_FFFF_FFFF)),
        0x0010_0000_0000_0000,
    );
}
