// tests/algebraic/hypot3.rs

//! `hypot3`: the correctly rounded three-dimensional norm.
//!
//! The tie constants k1 = (2^53 + 1)/3 and k2 = (2^53 + 7)/3 are odd and
//! below 2^53, as are 2k1 and 2k2, so (k, 2k, 2k) are exact doubles whose
//! norm is exactly 3k: an odd integer in [2^53, 2^54), where doubles are
//! spaced 2 apart, so every result below is an exact midpoint. 3k1 is
//! 1 (mod 4) and ties down; 3k2 is 3 (mod 4) and ties up. Every value was
//! computed in exact arithmetic during planning and re-checked through the
//! oracle; none came from the implementation.

use elementa::f64::{hypot, hypot3};

const K1: f64 = 3_002_399_751_580_331.0;
const K2: f64 = 3_002_399_751_580_333.0;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn hypot3_infinity_beats_nan() {
    assert_bits(
        hypot3(f64::INFINITY, f64::NAN, 1.0),
        f64::INFINITY.to_bits(),
    );
    assert_bits(
        hypot3(f64::NAN, f64::NEG_INFINITY, f64::NAN),
        f64::INFINITY.to_bits(),
    );
}

#[test]
fn hypot3_nan_inputs_are_canonicalized() {
    assert_bits(hypot3(f64::NAN, 1.0, 1.0), 0x7FF8_0000_0000_0000);
    assert_bits(
        hypot3(1.0, 1.0, f64::from_bits(0x7FF8_0000_0000_BEEF)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn hypot3_of_zeros_is_positive_zero() {
    assert_bits(hypot3(-0.0, 0.0, -0.0), 0);
}

#[test]
fn hypot3_exact_quadruples_pass_through() {
    assert_bits(hypot3(1.0, 2.0, 2.0), 3.0f64.to_bits());
    assert_bits(hypot3(2.0, 3.0, 6.0), 7.0f64.to_bits());
}

#[test]
fn hypot3_quadruple_tie_rounds_down() {
    // The root is exactly 3k1 = 2^53 + 1; its even neighbor is 2^53.
    assert_bits(
        hypot3(K1, 2.0 * K1, 2.0 * K1),
        9_007_199_254_740_992.0f64.to_bits(),
    );
}

#[test]
fn hypot3_quadruple_tie_rounds_up() {
    // The root is exactly 3k2 = 2^53 + 7; its even neighbor is 2^53 + 8.
    assert_bits(
        hypot3(K2, 2.0 * K2, 2.0 * K2),
        9_007_199_254_741_000.0f64.to_bits(),
    );
}

#[test]
fn hypot3_agrees_with_hypot() {
    assert_bits(hypot3(3.0, 4.0, 0.0), 5.0f64.to_bits());
    assert_bits(hypot3(3.0, 4.0, 0.0), hypot(3.0, 4.0).to_bits());
}
