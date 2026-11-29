// tests/transcendental/atan2.rs

//! The shipped tests for `empirical::atan2`: every special-value row of the
//! case table, the deepest cases of each list of the published hard-case
//! data, pairs built from the published arctangent hard cases in all four
//! quadrants (quadrants I and IV bit-equal to the arctangent of the ratio),
//! the constructed cases with the ratio-regime edges, and oddness in y on
//! every case.

use elementa::f64::empirical::atan2;

use crate::atan2_cases::{ATAN_PAIR_CASES, CORE_MATH_CASES, NAMED_CASES};

const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

/// RN(π), RN(π/2), RN(π/4) and RN(3π/4).
const RN_PI: u64 = 0x4009_21FB_5444_2D18;
const RN_HALF_PI: u64 = 0x3FF9_21FB_5444_2D18;
const RN_QUARTER_PI: u64 = 0x3FE9_21FB_5444_2D18;
const RN_3QUARTER_PI: u64 = 0x4002_D97C_7F33_21D2;

fn check(y_bits: u64, x_bits: u64, want_bits: u64) {
    let got = atan2(f64::from_bits(y_bits), f64::from_bits(x_bits)).to_bits();
    assert_eq!(
        got, want_bits,
        "atan2({y_bits:#018X}, {x_bits:#018X}) = {got:#018X}, want {want_bits:#018X}"
    );
}

/// Both signs of y: atan2 is odd in y, and the negation is exact.
fn check_odd(y_bits: u64, x_bits: u64, want_bits: u64) {
    check(y_bits, x_bits, want_bits);
    check(y_bits ^ (1 << 63), x_bits, want_bits ^ (1 << 63));
}

#[test]
fn atan2_nan_inputs_give_the_canonical_nan() {
    for (y, x) in [
        (0x7FF8_0000_0000_0000_u64, 0x3FF0_0000_0000_0000_u64),
        (0x3FF0_0000_0000_0000, 0x7FF8_0000_0000_0000),
        (0xFFF8_0000_0000_0000, 0xFFF8_0000_0000_0000),
        (0x7FF0_0000_0000_0001, 0x3FF0_0000_0000_0000),
        (0x0000_0000_0000_0000, 0x7FF4_0000_0000_BEEF),
        (0x7FF8_0000_0000_0000, 0x7FF0_0000_0000_0000),
        (0xFFFF_FFFF_FFFF_FFFF, 0x0000_0000_0000_0000),
    ] {
        check(y, x, CANONICAL_NAN);
    }
}

#[test]
fn atan2_zero_rows_follow_the_case_table() {
    // atan2(±0, +0) = ±0; atan2(±0, x > 0) = ±0.
    check_odd(0, 0x3FF0_0000_0000_0000, 0);
    check_odd(0, 0, 0);
    check_odd(0, 0x0000_0000_0000_0001, 0);
    // atan2(±0, −0) = ±RN(π); atan2(±0, x < 0) = ±RN(π).
    check_odd(0, 0x8000_0000_0000_0000, RN_PI);
    check_odd(0, 0xBFF0_0000_0000_0000, RN_PI);
    check_odd(0, 0x8000_0000_0000_0001, RN_PI);
    // atan2(±y, ±0) = ±RN(π/2) by the sign of y.
    check_odd(0x3FF0_0000_0000_0000, 0, RN_HALF_PI);
    check_odd(0x3FF0_0000_0000_0000, 0x8000_0000_0000_0000, RN_HALF_PI);
    check_odd(0x0000_0000_0000_0001, 0, RN_HALF_PI);
}

#[test]
fn atan2_infinity_rows_follow_the_case_table() {
    let inf = 0x7FF0_0000_0000_0000_u64;
    // atan2(±y, +∞) = ±0 and atan2(±y, −∞) = ±RN(π), finite y.
    check_odd(0x3FF0_0000_0000_0000, inf, 0);
    check_odd(0x7FEF_FFFF_FFFF_FFFF, inf, 0);
    check_odd(0x3FF0_0000_0000_0000, inf | (1 << 63), RN_PI);
    check_odd(0x0000_0000_0000_0001, inf | (1 << 63), RN_PI);
    // atan2(±∞, x) = ±RN(π/2), finite x of either sign.
    check_odd(inf, 0x3FF0_0000_0000_0000, RN_HALF_PI);
    check_odd(inf, 0xBFF0_0000_0000_0000, RN_HALF_PI);
    check_odd(inf, 0, RN_HALF_PI);
    // atan2(±∞, +∞) = ±RN(π/4); atan2(±∞, −∞) = ±RN(3π/4).
    check_odd(inf, inf, RN_QUARTER_PI);
    check_odd(inf, inf | (1 << 63), RN_3QUARTER_PI);
}

#[test]
fn atan2_equal_magnitudes_give_the_diagonal_angles() {
    for a in [
        0x3FF0_0000_0000_0000_u64, // 1
        0x3FF8_0000_0000_0000,     // 1.5
        0x0000_0000_0000_0001,     // the smallest subnormal
        0x7FEF_FFFF_FFFF_FFFF,     // the largest double
    ] {
        check_odd(a, a, RN_QUARTER_PI);
        check_odd(a, a | (1 << 63), RN_3QUARTER_PI);
    }
}

#[test]
fn atan2_published_hard_cases() {
    for &(y, x, want) in &CORE_MATH_CASES {
        check(y, x, want);
    }
}

#[test]
fn atan2_published_hard_cases_are_odd_in_y() {
    for &(y, x, want) in &CORE_MATH_CASES {
        if want == CANONICAL_NAN {
            check(y ^ (1 << 63), x, want);
        } else {
            check(y ^ (1 << 63), x, want ^ (1 << 63));
        }
    }
}

#[test]
fn atan2_pairs_from_the_arctangent_data() {
    for &(y, x, want) in &ATAN_PAIR_CASES {
        check(y, x, want);
        // An exact-double ratio with x > 0 equals the arctangent of the
        // ratio, bit for bit.
        let (yf, xf) = (f64::from_bits(y), f64::from_bits(x));
        if xf > 0.0 {
            let r = yf / xf;
            assert_eq!(
                want,
                elementa::f64::atan(r).to_bits(),
                "atan2({y:#018X}, {x:#018X}) equals atan of the exact ratio"
            );
        }
    }
}

#[test]
fn atan2_constructed_cases_and_regime_edges() {
    for &(y, x, want) in &NAMED_CASES {
        check(y, x, want);
        check(y ^ (1 << 63), x, want ^ (1 << 63));
    }
}
