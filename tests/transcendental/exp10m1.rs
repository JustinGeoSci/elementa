// tests/transcendental/exp10m1.rs

//! The shipped tests for `exp10m1`: special values, overflow and saturation,
//! the integers 1 to 22 (the tie at 16 named), the 32 doubles on each side
//! of every threshold and switch, and a selection of the CORE-MATH
//! `exp10m1.wc` hard cases (commit `48b66d27`) with the tiny range's named
//! cases, the deepest at 53 identical bits included, against results decided
//! by an independent multiple-precision evaluation; and odd symmetry on the
//! deepest tiny cases.

use crate::exp2m1_exp10m1_cases::{EXP10M1_HARD, EXP10M1_SEAMS};
use elementa::f64::exp10m1;

const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

fn check(x_bits: u64, want_bits: u64) {
    let got = exp10m1(f64::from_bits(x_bits)).to_bits();
    assert_eq!(
        got, want_bits,
        "exp10m1({x_bits:#018X}) = {got:#018X}, want {want_bits:#018X}"
    );
}

#[test]
fn exp10m1_nan_inputs_give_the_canonical_nan() {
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
fn exp10m1_zero_keeps_its_sign() {
    check(0x0000_0000_0000_0000, 0x0000_0000_0000_0000);
    check(0x8000_0000_0000_0000, 0x8000_0000_0000_0000);
}

#[test]
fn exp10m1_infinite_arguments() {
    check(0x7FF0_0000_0000_0000, 0x7FF0_0000_0000_0000); // 10^inf - 1 = inf
    check(0xFFF0_0000_0000_0000, 0xBFF0_0000_0000_0000); // 10^-inf - 1 = -1
}

#[test]
fn exp10m1_overflow_and_saturation() {
    check(0x4073_4413_509F_79FF, 0x7FF0_0000_0000_0000); // just above X_OVF
    check(f64::MAX.to_bits(), 0x7FF0_0000_0000_0000);
    check(0xC030_4170_4C06_8EF0, 0xBFF0_0000_0000_0000); // X_M1
    check(0xC030_4170_4C06_8EEF, 0xBFEF_FFFF_FFFF_FFFF); // just above it
    check(f64::MIN.to_bits(), 0xBFF0_0000_0000_0000);
}

#[test]
fn exp10m1_integers_are_exact_or_tie_to_even() {
    // 10^n - 1 for n = 1..=22, rounded to nearest from the exact integer:
    // exact up to 15, the tie 10^16 - 1 -> 10^16 (even), 10^n above.
    let mut p: u128 = 10;
    for n in 1..=22_u32 {
        let v = p - 1;
        let want = if v < 1 << 53 {
            #[allow(clippy::cast_precision_loss, reason = "below 2^53: exact")]
            let d = v as f64;
            d
        } else {
            #[allow(
                clippy::cast_precision_loss,
                reason = "10^n has at most 52 significant bits here"
            )]
            let d = p as f64;
            d
        };
        check(f64::from(n).to_bits(), want.to_bits());
        p *= 10;
    }
    check(16.0_f64.to_bits(), 1.0e16_f64.to_bits()); // the tie
    check(15.0_f64.to_bits(), 999_999_999_999_999.0_f64.to_bits());
}

#[test]
fn exp10m1_seams_match_the_oracle() {
    for &(x, want) in &EXP10M1_SEAMS {
        check(x, want);
    }
}

#[test]
fn exp10m1_hard_cases_from_the_published_data() {
    for &(x, want) in &EXP10M1_HARD {
        check(x, want);
    }
    // The file's deepest case (66 identical bits) and the tiny range's
    // deepest case (53), by name.
    check(0xBFE1_416C_72A5_88A6, 0xBFE6_C13E_386E_97B0);
    check(0x396C_C7DE_530C_7CD0, 0x3980_9149_3875_8590);
}

#[test]
fn exp10m1_is_odd_on_the_deepest_tiny_cases() {
    for bits in [
        0x0000_2CED_101D_BC14_u64, // a subnormal result, 55 identical bits
        0x0000_59DA_203B_7828,     // a subnormal result, 54
        0x0010_2531_CAAF_9730,     // the tiny range's lowest whole binade, 50
        0x396C_C7DE_530C_7CD0,     // the tiny range's deepest, 53
    ] {
        let x = f64::from_bits(bits);
        assert_eq!(
            exp10m1(-x).to_bits(),
            (-exp10m1(x)).to_bits(),
            "exp10m1(-{x:e})"
        );
    }
}
