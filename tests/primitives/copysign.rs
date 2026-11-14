// tests/primitives/copysign.rs

//! `copysign`: explicit bit-exact cases.
//!
//! Every comparison is on bits, not float equality, so signed zeros and NaN
//! payloads are distinguished.

use elementa::f64::copysign;

/// Asserts bit equality, printing both patterns on failure.
#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

// ===========================================================================
// Sign transfer on normal values
// ===========================================================================

#[test]
fn sign_from_positive_to_positive() {
    assert_bits(copysign(1.5, 2.0), 1.5f64.to_bits());
}

#[test]
fn sign_from_negative_to_positive() {
    assert_bits(copysign(1.5, -2.0), (-1.5f64).to_bits());
}

#[test]
fn sign_from_positive_to_negative() {
    assert_bits(copysign(-1.5, 2.0), 1.5f64.to_bits());
}

#[test]
fn sign_from_negative_to_negative() {
    assert_bits(copysign(-1.5, -2.0), (-1.5f64).to_bits());
}

// ===========================================================================
// Zeros
// ===========================================================================

#[test]
fn zero_takes_negative_sign() {
    assert_bits(copysign(0.0, -1.0), 0x8000_0000_0000_0000);
}

#[test]
fn negative_zero_takes_positive_sign() {
    assert_bits(copysign(-0.0, 1.0), 0x0000_0000_0000_0000);
}

#[test]
fn sign_of_zero_as_second_argument_is_used() {
    // Only y's sign bit matters, so -0.0 as y makes the result negative.
    assert_bits(copysign(3.0, -0.0), (-3.0f64).to_bits());
    assert_bits(copysign(-3.0, 0.0), 3.0f64.to_bits());
}

// ===========================================================================
// Infinities
// ===========================================================================

#[test]
fn infinity_takes_negative_sign() {
    assert_bits(copysign(f64::INFINITY, -1.0), f64::NEG_INFINITY.to_bits());
}

#[test]
fn negative_infinity_takes_positive_sign() {
    assert_bits(copysign(f64::NEG_INFINITY, 1.0), f64::INFINITY.to_bits());
}

// ===========================================================================
// Subnormal extremes and the largest finite value
// ===========================================================================

#[test]
fn smallest_subnormal_takes_negative_sign() {
    assert_bits(
        copysign(f64::from_bits(0x0000_0000_0000_0001), -1.0),
        0x8000_0000_0000_0001,
    );
}

#[test]
fn largest_subnormal_keeps_magnitude() {
    assert_bits(
        copysign(f64::from_bits(0x800F_FFFF_FFFF_FFFF), 1.0),
        0x000F_FFFF_FFFF_FFFF,
    );
}

#[test]
fn largest_finite_takes_negative_sign() {
    assert_bits(copysign(f64::MAX, -1.0), f64::MIN.to_bits());
}

// ===========================================================================
// NaN as the first argument: payload preserved, sign replaced
// ===========================================================================

#[test]
fn nan_payload_zero_takes_negative_sign() {
    // The quiet NaN with zero payload: 0x7ff8_0000_0000_0000.
    assert_bits(
        copysign(f64::from_bits(0x7FF8_0000_0000_0000), -1.0),
        0xFFF8_0000_0000_0000,
    );
}

#[test]
fn nan_low_payload_bit_is_preserved() {
    assert_bits(
        copysign(f64::from_bits(0x7FF8_0000_0000_0001), -1.0),
        0xFFF8_0000_0000_0001,
    );
}

#[test]
fn nan_high_payload_bits_are_preserved() {
    // A signaling-form pattern (quiet bit clear, payload nonzero) passes
    // through unchanged apart from the sign, because no arithmetic runs.
    assert_bits(
        copysign(f64::from_bits(0x7FF4_0000_0000_0000), -1.0),
        0xFFF4_0000_0000_0000,
    );
}

#[test]
fn negative_nan_takes_positive_sign() {
    assert_bits(
        copysign(f64::from_bits(0xFFF8_DEAD_BEEF_0001), 1.0),
        0x7FF8_DEAD_BEEF_0001,
    );
}

// ===========================================================================
// NaN as the second argument: only its sign bit matters
// ===========================================================================

#[test]
fn positive_nan_as_sign_source() {
    assert_bits(
        copysign(-2.0, f64::from_bits(0x7FF8_0000_0000_0001)),
        2.0f64.to_bits(),
    );
}

#[test]
fn negative_nan_as_sign_source() {
    assert_bits(
        copysign(2.0, f64::from_bits(0xFFF8_0000_0000_0001)),
        (-2.0f64).to_bits(),
    );
}
