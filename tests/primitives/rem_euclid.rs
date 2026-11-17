// tests/primitives/rem_euclid.rs

//! `rem_euclid`: the Euclidean remainder, correctly rounded.
//!
//! Every expected value was computed in exact arithmetic during planning
//! and re-checked through the oracle; none came from the implementation.

use elementa::f64::rem_euclid;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn rem_euclid_nan_cases_are_canonicalized() {
    assert_bits(rem_euclid(f64::NAN, 1.0), 0x7FF8_0000_0000_0000);
    assert_bits(rem_euclid(1.0, f64::NAN), 0x7FF8_0000_0000_0000);
    assert_bits(rem_euclid(f64::INFINITY, 1.0), 0x7FF8_0000_0000_0000);
    assert_bits(rem_euclid(1.0, 0.0), 0x7FF8_0000_0000_0000);
    assert_bits(rem_euclid(1.0, -0.0), 0x7FF8_0000_0000_0000);
}

#[test]
fn rem_euclid_zeros_keep_their_sign() {
    // A nonnegative fmod result is returned unchanged, -0 included.
    assert_bits(rem_euclid(-0.0, 3.0), 0x8000_0000_0000_0000);
    assert_bits(rem_euclid(0.0, 3.0), 0);
}

#[test]
fn rem_euclid_by_infinity() {
    assert_bits(rem_euclid(1.0, f64::INFINITY), 1.0f64.to_bits());
    // -1 + inf: std's formula gives +inf, and so does this one.
    assert_bits(rem_euclid(-1.0, f64::INFINITY), f64::INFINITY.to_bits());
    assert_bits(rem_euclid(-1.0, f64::NEG_INFINITY), f64::INFINITY.to_bits());
}

#[test]
fn rem_euclid_small_exact_values() {
    assert_bits(rem_euclid(-1.0, 3.0), 2.0f64.to_bits());
    assert_bits(rem_euclid(-1.0, -3.0), 2.0f64.to_bits());
    assert_bits(rem_euclid(7.5, 2.0), 1.5f64.to_bits());
    assert_bits(rem_euclid(-7.5, 2.0), 0.5f64.to_bits());
}

#[test]
fn rem_euclid_ties_round_to_even() {
    // 1 - 2^-54 is halfway between 1 - 2^-53 (odd) and 1 (even).
    assert_bits(
        rem_euclid(-f64::from_bits(0x3C90_0000_0000_0000), 1.0),
        1.0f64.to_bits(),
    );
    // 3 - 2^-52 is halfway between 3 - 2^-51 (odd) and 3 (even).
    assert_bits(
        rem_euclid(-f64::from_bits(0x3CB0_0000_0000_0000), 3.0),
        3.0f64.to_bits(),
    );
    // 1 - 3 * 2^-54 is halfway between 1 - 2^-52 (even) and 1 - 2^-53
    // (odd): this tie rounds down.
    assert_bits(
        rem_euclid(-f64::from_bits(0x3CA8_0000_0000_0000), 1.0),
        0x3FEF_FFFF_FFFF_FFFE,
    );
}

#[test]
fn rem_euclid_exact_just_below_y() {
    assert_bits(
        rem_euclid(-f64::from_bits(0x3CA0_0000_0000_0000), 1.0),
        0x3FEF_FFFF_FFFF_FFFF,
    );
}

#[test]
fn rem_euclid_sticky_rounds_up_to_max() {
    // MAX - 2^-1074 is far within half an ulp of MAX.
    assert_bits(rem_euclid(-f64::from_bits(1), f64::MAX), f64::MAX.to_bits());
}
