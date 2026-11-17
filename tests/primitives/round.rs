// tests/primitives/round.rs

//! `round`: rounding to nearest with ties away from zero, exact bit cases.

use elementa::f64::round;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn round_fixes_zeros_infinities_and_canonicalizes_nan() {
    assert_bits(round(0.0), 0.0f64.to_bits());
    assert_bits(round(-0.0), (-0.0f64).to_bits());
    assert_bits(round(f64::INFINITY), f64::INFINITY.to_bits());
    assert_bits(round(f64::NEG_INFINITY), f64::NEG_INFINITY.to_bits());
    assert_bits(
        round(f64::from_bits(0xFFF8_0000_0000_BEEF)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn round_ties_go_away_from_zero() {
    assert_bits(round(0.5), 1.0f64.to_bits());
    assert_bits(round(-0.5), (-1.0f64).to_bits());
    assert_bits(round(1.5), 2.0f64.to_bits());
    assert_bits(round(2.5), 3.0f64.to_bits());
    assert_bits(round(-2.5), (-3.0f64).to_bits());
    assert_bits(round(3.5), 4.0f64.to_bits());
}

#[test]
fn round_below_half_gives_a_zero_of_the_input_sign() {
    assert_bits(round(0.3), 0.0f64.to_bits());
    assert_bits(round(-0.3), (-0.0f64).to_bits());
    assert_bits(round(f64::from_bits(1)), 0.0f64.to_bits());
}

#[test]
fn round_of_the_largest_double_below_half_is_zero() {
    // 0.49999999999999994 is the predecessor of 0.5. The exact fraction
    // comparison sends it to 0; computing floor(x + 0.5) would send it to 1
    // because the addition itself rounds up to 1.0 first.
    assert_bits(
        round(f64::from_bits(0x3FDF_FFFF_FFFF_FFFF)),
        0.0f64.to_bits(),
    );
    assert_bits(
        round(f64::from_bits(0xBFDF_FFFF_FFFF_FFFF)),
        (-0.0f64).to_bits(),
    );
}

#[test]
fn round_carries_at_the_last_fractional_binade() {
    // 2^52 − 0.5: the half bit is bit 0 and the tie rounds up to 2^52.
    assert_bits(
        round(f64::from_bits(0x432F_FFFF_FFFF_FFFF)),
        0x4330_0000_0000_0000,
    );
    assert_bits(
        round(f64::from_bits(0xC32F_FFFF_FFFF_FFFF)),
        0xC330_0000_0000_0000,
    );
}

#[test]
fn round_returns_integers_unchanged() {
    for bits in [
        2.0f64.to_bits(),
        (-5.0f64).to_bits(),
        0x4330_0000_0000_0000,
        0x433F_FFFF_FFFF_FFFF,
        f64::MAX.to_bits(),
    ] {
        assert_bits(round(f64::from_bits(bits)), bits);
    }
}
