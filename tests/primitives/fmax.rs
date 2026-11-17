// tests/primitives/fmax.rs

//! `fmax`: the larger value, with a lone NaN treated as missing data.

use elementa::f64::fmax;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn fmax_one_nan_returns_the_number_unchanged() {
    assert_bits(
        fmax(f64::from_bits(0x7FF8_0000_0000_BEEF), 1.0),
        1.0f64.to_bits(),
    );
    assert_bits(
        fmax(1.0, f64::from_bits(0x7FF0_0000_0000_0001)),
        1.0f64.to_bits(),
    );
    // The surviving number's bits pass through exactly, −0 included.
    assert_bits(
        fmax(f64::from_bits(0x7FF8_0000_0000_0001), -0.0),
        0x8000_0000_0000_0000,
    );
    assert_bits(
        fmax(f64::from_bits(0xFFF4_0000_0000_0000), f64::INFINITY),
        f64::INFINITY.to_bits(),
    );
}

#[test]
fn fmax_two_nans_are_canonicalized() {
    assert_bits(
        fmax(
            f64::from_bits(0xFFF8_0000_0000_BEEF),
            f64::from_bits(0x7FF0_0000_0000_0001),
        ),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn fmax_orders_positive_zero_above_negative_zero() {
    assert_bits(fmax(-0.0, 0.0), 0x0000_0000_0000_0000);
    assert_bits(fmax(0.0, -0.0), 0x0000_0000_0000_0000);
}

#[test]
fn fmax_mixed_signs_pick_the_positive() {
    assert_bits(fmax(1.5, -2.5), 1.5f64.to_bits());
    assert_bits(fmax(-1.5, 2.5), 2.5f64.to_bits());
    assert_bits(fmax(f64::from_bits(1), 0.0), 0x0000_0000_0000_0001);
    assert_bits(
        fmax(f64::from_bits(0x8000_0000_0000_0001), -0.0),
        0x8000_0000_0000_0000,
    );
}

#[test]
fn fmax_equal_values_are_bit_identical_either_way() {
    assert_bits(fmax(-4.25, -4.25), (-4.25f64).to_bits());
}

#[test]
fn fmax_infinities_order_as_extremes() {
    assert_bits(fmax(f64::INFINITY, 1.0), f64::INFINITY.to_bits());
    assert_bits(fmax(f64::NEG_INFINITY, -1.0), (-1.0f64).to_bits());
}
