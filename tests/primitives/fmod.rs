// tests/primitives/fmod.rs

//! `fmod`: the truncated-division remainder, exact bit cases.

use elementa::f64::fmod;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn fmod_invalid_operands_give_the_canonical_nan() {
    assert_bits(
        fmod(f64::from_bits(0x7FF8_0000_0000_BEEF), 1.0),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        fmod(1.0, f64::from_bits(0xFFF0_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(fmod(f64::INFINITY, 2.0), 0x7FF8_0000_0000_0000);
    assert_bits(fmod(f64::NEG_INFINITY, 2.0), 0x7FF8_0000_0000_0000);
    assert_bits(fmod(1.0, 0.0), 0x7FF8_0000_0000_0000);
    assert_bits(fmod(1.0, -0.0), 0x7FF8_0000_0000_0000);
}

#[test]
fn fmod_zero_x_and_infinite_y_pass_x_through() {
    assert_bits(fmod(0.0, 3.0), 0.0f64.to_bits());
    assert_bits(fmod(-0.0, 3.0), (-0.0f64).to_bits());
    assert_bits(fmod(5.5, f64::INFINITY), 5.5f64.to_bits());
    assert_bits(fmod(-5.5, f64::NEG_INFINITY), (-5.5f64).to_bits());
}

#[test]
fn fmod_exact_multiples_give_a_zero_with_the_sign_of_x() {
    assert_bits(fmod(-6.0, 3.0), (-0.0f64).to_bits());
    assert_bits(fmod(6.0, -3.0), 0.0f64.to_bits());
}

#[test]
fn fmod_keeps_the_sign_of_x_and_truncates() {
    assert_bits(fmod(5.5, 2.0), 1.5f64.to_bits());
    assert_bits(fmod(-5.5, 2.0), (-1.5f64).to_bits());
    assert_bits(fmod(5.5, -2.0), 1.5f64.to_bits());
    assert_bits(fmod(1.5, 2.0), 1.5f64.to_bits()); // |x| < |y|: x unchanged
}

#[test]
fn fmod_survives_the_longest_division() {
    // MAX = (2^53 − 1)·2^971 is an exact multiple of 2^−1074, so the
    // remainder is +0 after a 2097-bit-wide division.
    assert_bits(fmod(f64::MAX, f64::from_bits(1)), 0.0f64.to_bits());
    // Against 3·2^−1074: (2^53 − 1)·2^2045 ≡ 1·2 ≡ 2 (mod 3), so the
    // remainder is 2·2^−1074.
    assert_bits(fmod(f64::MAX, f64::from_bits(3)), 0x0000_0000_0000_0002);
}

#[test]
fn fmod_can_return_a_subnormal_from_normal_inputs() {
    // x = 1.5·2^−1022 and y = 2^−1022 are both normal; the remainder
    // 2^−1023 is subnormal and exact.
    assert_bits(
        fmod(
            f64::from_bits(0x0018_0000_0000_0000),
            f64::from_bits(0x0010_0000_0000_0000),
        ),
        0x0008_0000_0000_0000,
    );
}
