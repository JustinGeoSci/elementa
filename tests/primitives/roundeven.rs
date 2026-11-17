// tests/primitives/roundeven.rs

//! `roundeven`: rounding to nearest with ties to even, exact bit cases.

use elementa::f64::roundeven;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn roundeven_fixes_zeros_infinities_and_canonicalizes_nan() {
    assert_bits(roundeven(0.0), 0.0f64.to_bits());
    assert_bits(roundeven(-0.0), (-0.0f64).to_bits());
    assert_bits(roundeven(f64::INFINITY), f64::INFINITY.to_bits());
    assert_bits(roundeven(f64::NEG_INFINITY), f64::NEG_INFINITY.to_bits());
    assert_bits(
        roundeven(f64::from_bits(0x7FF4_0000_0000_0000)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn roundeven_tie_at_half_goes_to_zero() {
    // The integer part of 0.5 is 0, which is even.
    assert_bits(roundeven(0.5), 0.0f64.to_bits());
    assert_bits(roundeven(-0.5), (-0.0f64).to_bits());
}

#[test]
fn roundeven_ties_pick_the_even_neighbor() {
    assert_bits(roundeven(1.5), 2.0f64.to_bits()); // 1 odd → up
    assert_bits(roundeven(2.5), 2.0f64.to_bits()); // 2 even → down
    assert_bits(roundeven(-2.5), (-2.0f64).to_bits());
    assert_bits(roundeven(3.5), 4.0f64.to_bits()); // 3 odd → up
}

#[test]
fn roundeven_above_half_rounds_up_below_half_rounds_down() {
    assert_bits(roundeven(0.500_000_1), 1.0f64.to_bits());
    assert_bits(
        roundeven(f64::from_bits(0x3FDF_FFFF_FFFF_FFFF)),
        0.0f64.to_bits(),
    );
    assert_bits(roundeven(2.499_999), 2.0f64.to_bits());
    assert_bits(roundeven(-0.3), (-0.0f64).to_bits());
}

#[test]
fn roundeven_parity_crosses_the_implicit_bit() {
    // 1.5 sits in the first binade, where the units bit is the implicit
    // leading 1 that the stored fraction does not contain. Reading parity
    // from the full significand sends the tie up to 2.
    assert_bits(
        roundeven(f64::from_bits(0x3FF8_0000_0000_0000)),
        2.0f64.to_bits(),
    );
}

#[test]
fn roundeven_carries_at_the_last_fractional_binade() {
    // 2^52 − 0.5 ties against 2^52 − 1 (odd) and 2^52 (even): up it goes,
    // with the carry into the exponent field.
    assert_bits(
        roundeven(f64::from_bits(0x432F_FFFF_FFFF_FFFF)),
        0x4330_0000_0000_0000,
    );
    assert_bits(
        roundeven(f64::from_bits(0xC32F_FFFF_FFFF_FFFF)),
        0xC330_0000_0000_0000,
    );
}

#[test]
fn roundeven_returns_integers_unchanged() {
    for bits in [
        1.0f64.to_bits(),
        (-6.0f64).to_bits(),
        0x4330_0000_0000_0000,
        0x433F_FFFF_FFFF_FFFF,
        f64::MIN.to_bits(),
    ] {
        assert_bits(roundeven(f64::from_bits(bits)), bits);
    }
}
