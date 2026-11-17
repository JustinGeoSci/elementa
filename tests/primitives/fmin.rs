// tests/primitives/fmin.rs

//! `fmin`: the smaller value, with a lone NaN treated as missing data.

use elementa::f64::fmin;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn fmin_one_nan_returns_the_number_unchanged() {
    assert_bits(
        fmin(f64::from_bits(0x7FF8_0000_0000_BEEF), 1.0),
        1.0f64.to_bits(),
    );
    assert_bits(
        fmin(1.0, f64::from_bits(0xFFF8_0000_0000_0001)),
        1.0f64.to_bits(),
    );
    // A signaling-form NaN loses the same way: there are no flags here.
    assert_bits(
        fmin(f64::from_bits(0x7FF0_0000_0000_0001), 2.5),
        2.5f64.to_bits(),
    );
    // The surviving number's bits pass through exactly, −0 included.
    assert_bits(
        fmin(f64::from_bits(0x7FF4_0000_0000_0000), -0.0),
        0x8000_0000_0000_0000,
    );
}

#[test]
fn fmin_two_nans_are_canonicalized() {
    assert_bits(
        fmin(
            f64::from_bits(0x7FF8_0000_0000_BEEF),
            f64::from_bits(0xFFF0_0000_0000_0001),
        ),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn fmin_orders_negative_zero_below_positive_zero() {
    assert_bits(fmin(0.0, -0.0), 0x8000_0000_0000_0000);
    assert_bits(fmin(-0.0, 0.0), 0x8000_0000_0000_0000);
}

#[test]
fn fmin_mixed_signs_pick_the_negative() {
    assert_bits(fmin(1.5, -2.5), (-2.5f64).to_bits());
    assert_bits(fmin(-1.5, 2.5), (-1.5f64).to_bits());
    assert_bits(fmin(f64::from_bits(1), 0.0), 0.0f64.to_bits()); // MIN_SUB > +0
    assert_bits(
        fmin(f64::from_bits(0x8000_0000_0000_0001), f64::from_bits(1)),
        0x8000_0000_0000_0001,
    );
}

#[test]
fn fmin_equal_values_are_bit_identical_either_way() {
    assert_bits(fmin(3.5, 3.5), 3.5f64.to_bits());
}

#[test]
fn fmin_infinities_order_as_extremes() {
    assert_bits(fmin(f64::NEG_INFINITY, -1.0), f64::NEG_INFINITY.to_bits());
    assert_bits(fmin(f64::INFINITY, 1.0), 1.0f64.to_bits());
    assert_bits(
        fmin(f64::NEG_INFINITY, f64::from_bits(0x7FF8_0000_0000_0001)),
        f64::NEG_INFINITY.to_bits(),
    );
}
