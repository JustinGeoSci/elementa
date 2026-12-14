// tests/transcendental/exp2m1.rs

//! The shipped tests for `exp2m1`: special values, overflow and saturation
//! (the tie at −54 named), every exactly rounded integer in [−53, 1023] (the
//! tie at 54 named), the 32 doubles on each side of every threshold and
//! switch, and a selection of the CORE-MATH `exp2m1.wc` hard cases (commit
//! `48b66d27`) with the tiny ranges' named cases, against results decided by
//! an independent multiple-precision evaluation; and odd symmetry on the
//! deepest tiny cases.

use crate::exp2m1_exp10m1_cases::{EXP2M1_HARD, EXP2M1_SEAMS};
use elementa::f64::exp2m1;

const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

fn check(x_bits: u64, want_bits: u64) {
    let got = exp2m1(f64::from_bits(x_bits)).to_bits();
    assert_eq!(
        got, want_bits,
        "exp2m1({x_bits:#018X}) = {got:#018X}, want {want_bits:#018X}"
    );
}

#[test]
fn exp2m1_nan_inputs_give_the_canonical_nan() {
    for bits in [
        0x7FF8_0000_0000_0000_u64, // quiet NaN
        0xFFF8_0000_0000_0000,     // negative quiet NaN
        0x7FF8_0000_0000_BEEF,     // payload
        0x7FF0_0000_0000_0001,     // signaling pattern
        0xFFFF_FFFF_FFFF_FFFF,     // all ones
    ] {
        check(bits, CANONICAL_NAN);
    }
}

#[test]
fn exp2m1_zero_keeps_its_sign() {
    check(0x0000_0000_0000_0000, 0x0000_0000_0000_0000);
    check(0x8000_0000_0000_0000, 0x8000_0000_0000_0000);
}

#[test]
fn exp2m1_infinite_arguments() {
    check(0x7FF0_0000_0000_0000, 0x7FF0_0000_0000_0000); // 2^inf - 1 = inf
    check(0xFFF0_0000_0000_0000, 0xBFF0_0000_0000_0000); // 2^-inf - 1 = -1
}

#[test]
fn exp2m1_overflow_and_saturation() {
    check(1024.0_f64.to_bits(), 0x7FF0_0000_0000_0000);
    check(f64::MAX.to_bits(), 0x7FF0_0000_0000_0000);
    // -54 is the tie -1 + 2^-54, to even (-1); below it, -1; just above, the
    // next double above -1.
    check((-54.0_f64).to_bits(), 0xBFF0_0000_0000_0000);
    check((-54.0_f64).to_bits() + 1, 0xBFF0_0000_0000_0000);
    check((-54.0_f64).to_bits() - 1, 0xBFEF_FFFF_FFFF_FFFF);
    check(f64::MIN.to_bits(), 0xBFF0_0000_0000_0000);
}

/// 2ⁿ − 1 rounded to nearest, ties to even, computed here from bit patterns
/// alone: exact for −53 ≤ n ≤ 53, the tie 2⁵⁴ − 1 → 2⁵⁴ at 54, and 2ⁿ above.
fn two_pow_minus_one(n: i32) -> u64 {
    let pow = |k: i32| f64::from_bits(u64::try_from(1023 + k).expect("normal") << 52);
    if n >= 54 {
        pow(n).to_bits()
    } else if n >= 1 {
        // 2^n - 1 = (2^n - 1) ones: an n-bit significand.
        let ones = (1_u64 << n) - 1;
        #[allow(clippy::cast_precision_loss, reason = "at most 53 bits: exact")]
        let v = ones as f64;
        v.to_bits()
    } else {
        // -(1 - 2^n): 1 - 2^n has |n| ones below the binary point.
        let m = u32::try_from(-n).expect("n < 1");
        let ones = (1_u64 << m) - 1;
        #[allow(clippy::cast_precision_loss, reason = "at most 53 bits: exact")]
        let v = -(ones as f64) * pow(-i32::try_from(m).expect("m"));
        v.to_bits()
    }
}

#[test]
fn exp2m1_integers_are_exact_or_tie_to_even() {
    for n in -53_i32..=1023 {
        if n == 0 {
            continue;
        }
        check(f64::from(n).to_bits(), two_pow_minus_one(n));
    }
    // The tie at 54: 2^54 - 1 is halfway between 2^54 - 2 and 2^54.
    check(54.0_f64.to_bits(), 0x4350_0000_0000_0000);
    check(53.0_f64.to_bits(), 0x433F_FFFF_FFFF_FFFF);
    check(55.0_f64.to_bits(), 0x4360_0000_0000_0000);
    check(1023.0_f64.to_bits(), 0x7FE0_0000_0000_0000);
    check((-53.0_f64).to_bits(), 0xBFEF_FFFF_FFFF_FFFF);
}

#[test]
fn exp2m1_seams_match_the_oracle() {
    for &(x, want) in &EXP2M1_SEAMS {
        check(x, want);
    }
}

#[test]
fn exp2m1_hard_cases_from_the_published_data() {
    for &(x, want) in &EXP2M1_HARD {
        check(x, want);
    }
    // The file's deepest case (58 identical bits) and the tiny ranges'
    // deepest named case (52), by name.
    check(0xBF73_918E_8608_BD5B, 0xBF6B_153B_F528_32F9);
    check(0x0020_4F0B_79A8_F317, 0x0016_9BD7_523B_4E1F);
}

#[test]
fn exp2m1_is_odd_on_the_deepest_tiny_cases() {
    for bits in [
        0x0007_F839_D162_B07F_u64, // a subnormal result, 53 identical bits
        0x000F_F073_A2C5_60FE,     // a subnormal result, 52
        0x0020_4F0B_79A8_F317,     // 2^-1022 <= x < 2^-1021, 52
        0x394F_E0E7_458A_C1FC,     // the deepest explicit input's magnitude
    ] {
        let x = f64::from_bits(bits);
        assert_eq!(
            exp2m1(-x).to_bits(),
            (-exp2m1(x)).to_bits(),
            "exp2m1(-{x:e})"
        );
    }
}
