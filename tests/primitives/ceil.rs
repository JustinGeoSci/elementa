// tests/primitives/ceil.rs

//! `ceil`: rounding toward positive infinity, exact bit cases.

use elementa::f64::ceil;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn ceil_fixes_zeros_infinities_and_canonicalizes_nan() {
    assert_bits(ceil(0.0), 0.0f64.to_bits());
    assert_bits(ceil(-0.0), (-0.0f64).to_bits());
    assert_bits(ceil(f64::INFINITY), f64::INFINITY.to_bits());
    assert_bits(ceil(f64::NEG_INFINITY), f64::NEG_INFINITY.to_bits());
    assert_bits(
        ceil(f64::from_bits(0xFFF8_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn ceil_of_small_negatives_is_negative_zero() {
    // IEEE 754-2019 §6.3: the result takes the operand's sign, so these are
    // −0, not +0.
    assert_bits(ceil(-0.5), (-0.0f64).to_bits());
    assert_bits(ceil(-0.999_999), (-0.0f64).to_bits());
    assert_bits(
        ceil(f64::from_bits(0x8000_0000_0000_0001)),
        (-0.0f64).to_bits(),
    );
}

#[test]
fn ceil_of_small_positives_is_one() {
    assert_bits(ceil(0.5), 1.0f64.to_bits());
    assert_bits(ceil(0.000_001), 1.0f64.to_bits());
    assert_bits(ceil(f64::from_bits(1)), 1.0f64.to_bits());
}

#[test]
fn ceil_steps_positives_up_and_truncates_negatives() {
    assert_bits(ceil(1.5), 2.0f64.to_bits());
    assert_bits(ceil(-1.5), (-1.0f64).to_bits());
    assert_bits(ceil(2.5), 3.0f64.to_bits());
    assert_bits(ceil(-2.5), (-2.0f64).to_bits());
}

#[test]
fn ceil_carries_across_the_last_fractional_binade() {
    // ceil(2^52 − 0.5) = 2^52: the increment carries into the exponent.
    assert_bits(
        ceil(f64::from_bits(0x432F_FFFF_FFFF_FFFF)),
        0x4330_0000_0000_0000,
    );
    assert_bits(
        ceil(f64::from_bits(0xC32F_FFFF_FFFF_FFFF)),
        0xC32F_FFFF_FFFF_FFFE,
    );
}

#[test]
fn ceil_returns_integers_unchanged() {
    for bits in [
        3.0f64.to_bits(),
        (-1.0f64).to_bits(),
        0x4330_0000_0000_0000,
        0x433F_FFFF_FFFF_FFFF,
        f64::MIN.to_bits(),
    ] {
        assert_bits(ceil(f64::from_bits(bits)), bits);
    }
}
