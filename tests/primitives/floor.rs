// tests/primitives/floor.rs

//! `floor`: rounding toward negative infinity, exact bit cases.

use elementa::f64::floor;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn floor_fixes_zeros_infinities_and_canonicalizes_nan() {
    assert_bits(floor(0.0), 0.0f64.to_bits());
    assert_bits(floor(-0.0), (-0.0f64).to_bits());
    assert_bits(floor(f64::INFINITY), f64::INFINITY.to_bits());
    assert_bits(floor(f64::NEG_INFINITY), f64::NEG_INFINITY.to_bits());
    assert_bits(
        floor(f64::from_bits(0x7FF8_0000_0000_BEEF)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn floor_below_one_keeps_the_positive_zero_sign() {
    assert_bits(floor(0.5), 0.0f64.to_bits());
    assert_bits(floor(0.999_999), 0.0f64.to_bits());
    assert_bits(floor(f64::from_bits(1)), 0.0f64.to_bits()); // smallest subnormal
}

#[test]
fn floor_of_small_negatives_is_minus_one() {
    assert_bits(floor(-0.5), (-1.0f64).to_bits());
    assert_bits(floor(-0.000_001), (-1.0f64).to_bits());
    assert_bits(
        floor(f64::from_bits(0x8000_0000_0000_0001)),
        (-1.0f64).to_bits(),
    );
}

#[test]
fn floor_truncates_positives_and_steps_negatives_down() {
    assert_bits(floor(1.5), 1.0f64.to_bits());
    assert_bits(floor(-1.5), (-2.0f64).to_bits());
    assert_bits(floor(2.5), 2.0f64.to_bits());
    assert_bits(floor(-2.5), (-3.0f64).to_bits());
}

#[test]
fn floor_at_the_last_fractional_binade() {
    // 2^52 − 0.5 has its half bit at position 0 (E = 1074).
    assert_bits(
        floor(f64::from_bits(0x432F_FFFF_FFFF_FFFF)),
        0x432F_FFFF_FFFF_FFFE,
    );
    assert_bits(
        floor(f64::from_bits(0xC32F_FFFF_FFFF_FFFF)),
        0xC330_0000_0000_0000,
    );
}

#[test]
fn floor_returns_integers_unchanged() {
    for bits in [
        1.0f64.to_bits(),
        (-7.0f64).to_bits(),
        0x4330_0000_0000_0000, // 2^52
        0x433F_FFFF_FFFF_FFFF, // 2^53 − 1
        f64::MAX.to_bits(),
    ] {
        assert_bits(floor(f64::from_bits(bits)), bits);
    }
}
