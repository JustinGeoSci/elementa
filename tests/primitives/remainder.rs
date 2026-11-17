// tests/primitives/remainder.rs

//! `remainder`: the IEEE nearest-multiple remainder, exact bit cases.

use elementa::f64::remainder;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn remainder_invalid_operands_give_the_canonical_nan() {
    assert_bits(
        remainder(f64::from_bits(0x7FF4_0000_0000_0000), 1.0),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        remainder(1.0, f64::from_bits(0xFFF8_0000_0000_BEEF)),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(remainder(f64::INFINITY, 2.0), 0x7FF8_0000_0000_0000);
    assert_bits(remainder(1.0, 0.0), 0x7FF8_0000_0000_0000);
}

#[test]
fn remainder_zero_x_and_infinite_y_pass_x_through() {
    assert_bits(remainder(0.0, 3.0), 0.0f64.to_bits());
    assert_bits(remainder(-0.0, 3.0), (-0.0f64).to_bits());
    assert_bits(remainder(5.5, f64::INFINITY), 5.5f64.to_bits());
}

#[test]
fn remainder_exact_multiples_give_a_zero_with_the_sign_of_x() {
    assert_bits(remainder(-6.0, 3.0), (-0.0f64).to_bits());
    assert_bits(remainder(6.0, -3.0), 0.0f64.to_bits());
}

#[test]
fn remainder_ties_go_to_the_even_quotient() {
    // 5/2 = 2.5 ties between n = 2 and n = 3: even n = 2 gives r = +1.
    assert_bits(remainder(5.0, 2.0), 1.0f64.to_bits());
    // 7/2 = 3.5 ties between n = 3 and n = 4: even n = 4 gives r = −1.
    assert_bits(remainder(7.0, 2.0), (-1.0f64).to_bits());
}

#[test]
fn remainder_flips_at_the_adjacent_exponent() {
    // 3/4 is above one half, so the nearest multiple is y itself and the
    // remainder flips sign: 3 − 4 = −1. This is the ey = ex + 1 path.
    assert_bits(remainder(3.0, 4.0), (-1.0f64).to_bits());
    assert_bits(remainder(-3.0, 4.0), 1.0f64.to_bits());
    // 2/4 is the half tie with quotient 0, which is even: x unchanged.
    assert_bits(remainder(2.0, 4.0), 2.0f64.to_bits());
    // 1/4 is below one half: x unchanged.
    assert_bits(remainder(1.0, 4.0), 1.0f64.to_bits());
}

#[test]
fn remainder_magnitude_is_at_most_half_of_y() {
    assert_bits(remainder(5.5, 2.0), (-0.5f64).to_bits()); // n = 3
    assert_bits(remainder(6.5, 2.0), 0.5f64.to_bits()); // n = 3
}

#[test]
fn remainder_survives_the_longest_division() {
    // (2^53 − 1)·2^2045 ≡ 2 (mod 3), and 2 > 3/2, so the nearest multiple
    // is one further: the remainder is 2 − 3 = −1 quantum.
    assert_bits(
        remainder(f64::MAX, f64::from_bits(3)),
        0x8000_0000_0000_0001,
    );
}
