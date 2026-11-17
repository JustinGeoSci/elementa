// tests/algebraic/hypotn.rs

//! `hypotn`: the correctly rounded Euclidean norm of a slice.
//!
//! Every expected value was computed in exact arithmetic during planning
//! and re-checked through the oracle; none came from the implementation.

use elementa::f64::{hypot, hypot3, hypotn};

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
fn hypotn_empty_slice_is_positive_zero() {
    assert_bits(hypotn(&[]), 0);
}

#[test]
fn hypotn_nan_is_canonicalized() {
    assert_bits(hypotn(&[f64::NAN]), 0x7FF8_0000_0000_0000);
}

#[test]
fn hypotn_later_infinity_beats_earlier_nan() {
    // The NaN comes first; the infinity after it must still win.
    assert_bits(hypotn(&[f64::NAN, f64::INFINITY]), f64::INFINITY.to_bits());
}

#[test]
fn hypotn_infinity_is_positive() {
    assert_bits(hypotn(&[f64::NEG_INFINITY]), f64::INFINITY.to_bits());
}

#[test]
fn hypotn_zeros_are_positive_zero() {
    assert_bits(hypotn(&[-0.0]), 0);
    assert_bits(hypotn(&[-0.0, -0.0]), 0);
}

#[test]
fn hypotn_single_element_is_its_absolute_value() {
    assert_bits(hypotn(&[-2.5]), 2.5f64.to_bits());
}

#[test]
fn hypotn_tiny_term_breaks_a_tie() {
    // hypot3(k1, 2k1, 2k1) ties down to 2^53; a fourth term of 2^-1074
    // lifts the exact sum above the midpoint, so it must round up.
    assert_bits(
        hypotn(&[K1, 2.0 * K1, 2.0 * K1, f64::from_bits(1)]),
        9_007_199_254_740_994.0f64.to_bits(),
    );
}

#[test]
fn hypotn_ignores_order_and_signs() {
    assert_bits(
        hypotn(&[-2.0 * K2, K2, -2.0 * K2]),
        9_007_199_254_741_000.0f64.to_bits(),
    );
}

#[test]
fn hypotn_agrees_with_hypot_and_hypot3() {
    let (x, y) = (
        f64::from_bits(0x3FF0_0000_0000_0001),
        f64::from_bits(0x4000_0000_0000_0003),
    );
    assert_bits(hypotn(&[x, y]), hypot(x, y).to_bits());
    assert_bits(
        hypotn(&[K2, 2.0 * K2, 2.0 * K2]),
        hypot3(K2, 2.0 * K2, 2.0 * K2).to_bits(),
    );
}

#[test]
fn hypotn_long_slices_accumulate_exactly() {
    // 2^20 ones: the root of 2^20 is 1024.
    assert_bits(hypotn(&vec![1.0; 1 << 20]), 1024.0f64.to_bits());
    // 2^16 copies of 2^1000: the sum 2^2016 sits in the accumulator's high
    // limbs, and the root 2^1008 is exact.
    let big = f64::from_bits(0x7E70_0000_0000_0000); // 2^1000
    assert_bits(hypotn(&vec![big; 1 << 16]), 0x7EF0_0000_0000_0000);
    // Four copies of MAX: 2*MAX overflows to +inf.
    assert_bits(hypotn(&[f64::MAX; 4]), f64::INFINITY.to_bits());
    // Four copies of 2^-1074: 2^-1073, subnormal and exact.
    assert_bits(hypotn(&[f64::from_bits(1); 4]), 2);
}
