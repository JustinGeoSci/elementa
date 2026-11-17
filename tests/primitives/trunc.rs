// tests/primitives/trunc.rs

//! `trunc`: rounding toward zero, exact bit cases.

use elementa::f64::trunc;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn trunc_fixes_zeros_infinities_and_canonicalizes_nan() {
    assert_bits(trunc(0.0), 0.0f64.to_bits());
    assert_bits(trunc(-0.0), (-0.0f64).to_bits());
    assert_bits(trunc(f64::INFINITY), f64::INFINITY.to_bits());
    assert_bits(trunc(f64::NEG_INFINITY), f64::NEG_INFINITY.to_bits());
    assert_bits(
        trunc(f64::from_bits(0x7FF0_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn trunc_below_one_gives_a_zero_of_the_input_sign() {
    assert_bits(trunc(0.999_999), 0.0f64.to_bits());
    assert_bits(trunc(-0.999_999), (-0.0f64).to_bits());
    assert_bits(trunc(0.5), 0.0f64.to_bits());
    assert_bits(trunc(-0.5), (-0.0f64).to_bits());
    assert_bits(
        trunc(f64::from_bits(0x8000_0000_0000_0001)),
        (-0.0f64).to_bits(),
    );
}

#[test]
fn trunc_drops_the_fraction_toward_zero_for_both_signs() {
    assert_bits(trunc(1.5), 1.0f64.to_bits());
    assert_bits(trunc(-1.5), (-1.0f64).to_bits());
    assert_bits(trunc(3.999_999), 3.0f64.to_bits());
    assert_bits(trunc(-3.999_999), (-3.0f64).to_bits());
}

#[test]
fn trunc_with_the_top_fraction_bit_set() {
    // 1.5's fraction is exactly the top fraction bit: a mask one bit short
    // would leave it behind.
    assert_bits(
        trunc(f64::from_bits(0x3FF8_0000_0000_0000)),
        1.0f64.to_bits(),
    );
}

#[test]
fn trunc_at_the_last_fractional_binade() {
    assert_bits(
        trunc(f64::from_bits(0x432F_FFFF_FFFF_FFFF)),
        0x432F_FFFF_FFFF_FFFE,
    );
    assert_bits(
        trunc(f64::from_bits(0xC32F_FFFF_FFFF_FFFF)),
        0xC32F_FFFF_FFFF_FFFE,
    );
}

#[test]
fn trunc_returns_integers_unchanged() {
    for bits in [
        1.0f64.to_bits(),
        (-2.0f64).to_bits(),
        0x4330_0000_0000_0000,
        0x433F_FFFF_FFFF_FFFF,
        f64::MAX.to_bits(),
    ] {
        assert_bits(trunc(f64::from_bits(bits)), bits);
    }
}
