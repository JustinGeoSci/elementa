// tests/primitives/logb.rs

//! `logb`: the exponent as a floating-point value, exact.

use elementa::f64::logb;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn zero_gives_negative_infinity() {
    assert_bits(logb(0.0), f64::NEG_INFINITY.to_bits());
    assert_bits(logb(-0.0), f64::NEG_INFINITY.to_bits());
}

#[test]
fn infinity_gives_positive_infinity_for_both_signs() {
    assert_bits(logb(f64::INFINITY), f64::INFINITY.to_bits());
    assert_bits(logb(f64::NEG_INFINITY), f64::INFINITY.to_bits());
}

#[test]
fn nan_is_canonicalized_by_logb() {
    assert_bits(
        logb(f64::from_bits(0xFFF8_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn exponents_of_exact_powers() {
    assert_bits(logb(1.0), 0.0f64.to_bits());
    assert_bits(logb(-2.0), 1.0f64.to_bits());
    assert_bits(logb(0.5), (-1.0f64).to_bits());
}

#[test]
fn values_inside_a_binade_share_its_exponent() {
    assert_bits(logb(1.999_999), 0.0f64.to_bits());
    assert_bits(logb(-3.5), 1.0f64.to_bits());
}

#[test]
fn subnormals_report_their_true_exponent() {
    assert_bits(
        logb(f64::from_bits(0x0000_0000_0000_0001)),
        (-1074.0f64).to_bits(),
    );
    assert_bits(
        logb(f64::from_bits(0x000F_FFFF_FFFF_FFFF)),
        (-1023.0f64).to_bits(),
    );
}

#[test]
fn extremes_of_the_normal_range() {
    assert_bits(
        logb(f64::from_bits(0x0010_0000_0000_0000)),
        (-1022.0f64).to_bits(),
    );
    assert_bits(logb(f64::MAX), 1023.0f64.to_bits());
}
