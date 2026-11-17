// tests/primitives/frexp.rs

//! `frexp`: explicit bit-exact cases. Comparisons are on bits, so signed
//! zeros and exact fractions are distinguished.

use elementa::f64::frexp;

#[track_caller]
fn assert_split(x: f64, expected_m: u64, expected_e: i32) {
    let (m, e) = frexp(x);
    let got = m.to_bits();
    assert!(
        got == expected_m,
        "fraction: got 0x{got:016x}, expected 0x{expected_m:016x}"
    );
    assert!(e == expected_e, "exponent: got {e}, expected {expected_e}");
}

#[test]
fn zero_passes_through_with_exponent_zero() {
    assert_split(0.0, 0x0000_0000_0000_0000, 0);
    assert_split(-0.0, 0x8000_0000_0000_0000, 0);
}

#[test]
fn infinity_passes_through_with_exponent_zero() {
    assert_split(f64::INFINITY, 0x7FF0_0000_0000_0000, 0);
    assert_split(f64::NEG_INFINITY, 0xFFF0_0000_0000_0000, 0);
}

#[test]
fn nan_is_canonicalized_with_exponent_zero() {
    assert_split(
        f64::from_bits(0x7FF8_0000_0000_BEEF),
        0x7FF8_0000_0000_0000,
        0,
    );
    assert_split(
        f64::from_bits(0xFFF4_0000_0000_0001),
        0x7FF8_0000_0000_0000,
        0,
    );
}

#[test]
fn one_splits_into_half_and_one() {
    // 1 = 0.5 · 2^1.
    assert_split(1.0, 0.5f64.to_bits(), 1);
}

#[test]
fn negative_values_keep_their_sign() {
    // −1.5 = −0.75 · 2^1.
    assert_split(-1.5, (-0.75f64).to_bits(), 1);
}

#[test]
fn smallest_subnormal_normalizes_fully() {
    // 2^−1074 = 0.5 · 2^−1073: the fraction is exactly one half even though
    // the input has a single significand bit.
    assert_split(
        f64::from_bits(0x0000_0000_0000_0001),
        0.5f64.to_bits(),
        -1073,
    );
}

#[test]
fn largest_subnormal_splits_exactly() {
    // (2^52 − 1)·2^−1074 = ((2^53 − 2)/2^53) · 2^−1022.
    assert_split(
        f64::from_bits(0x000F_FFFF_FFFF_FFFF),
        0x3FEF_FFFF_FFFF_FFFE,
        -1022,
    );
}

#[test]
fn smallest_normal_splits_exactly() {
    // 2^−1022 = 0.5 · 2^−1021.
    assert_split(
        f64::from_bits(0x0010_0000_0000_0000),
        0.5f64.to_bits(),
        -1021,
    );
}

#[test]
fn largest_finite_splits_exactly() {
    // MAX = ((2^53 − 1)/2^53) · 2^1024.
    assert_split(f64::MAX, 0x3FEF_FFFF_FFFF_FFFF, 1024);
}

#[test]
fn fraction_reassembles_across_binades() {
    // Round trip m·2^e = x for a spread of exponents, checked exactly with
    // the crate's own correctly rounded scaling (exact here, since
    // reassembly never rounds).
    for x in [3.0, 0.1, 1e300, 1e-300, 6.25e-310] {
        let (m, e) = frexp(x);
        assert_eq!(elementa::f64::ldexp(m, e).to_bits(), x.to_bits());
    }
}
