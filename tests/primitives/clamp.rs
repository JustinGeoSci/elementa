// tests/primitives/clamp.rs

//! `clamp`: a total clamp with -0 ordered below +0.

use elementa::f64::clamp;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn clamp_nan_arguments_are_canonicalized() {
    assert_bits(clamp(f64::NAN, 0.0, 1.0), 0x7FF8_0000_0000_0000);
    // A negative NaN lo and a positive NaN hi: as bit patterns these sit
    // outside every interval, so only the NaN check itself can reject them.
    assert_bits(
        clamp(0.5, f64::from_bits(0xFFF8_0000_0000_0000), 1.0),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        clamp(0.5, 0.0, f64::from_bits(0x7FF8_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn clamp_empty_intervals_are_nan() {
    assert_bits(clamp(0.5, 2.0, 1.0), 0x7FF8_0000_0000_0000);
    // -0 orders below +0, so [+0, -0] is empty.
    assert_bits(clamp(0.5, 0.0, -0.0), 0x7FF8_0000_0000_0000);
}

#[test]
fn clamp_orders_the_zeros() {
    // Where core's numeric clamp returns -0 here, this one returns +0.
    assert_bits(clamp(-0.0, 0.0, 1.0), 0);
    assert_bits(clamp(0.0, -1.0, -0.0), 0x8000_0000_0000_0000);
}

#[test]
fn clamp_selects_one_of_its_arguments() {
    assert_bits(clamp(5.0, 2.0, 2.0), 2.0f64.to_bits());
    assert_bits(clamp(f64::NEG_INFINITY, -1.0, 1.0), (-1.0f64).to_bits());
    assert_bits(clamp(f64::INFINITY, -1.0, 1.0), 1.0f64.to_bits());
    assert_bits(
        clamp(0.5, f64::NEG_INFINITY, f64::INFINITY),
        0.5f64.to_bits(),
    );
}
