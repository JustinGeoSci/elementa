// tests/transcendental/acosh.rs

//! The shipped tests for `acosh`: special values, the exact case
//! acosh(1) = +0, the 32 doubles on each side of every threshold and switch,
//! and a selection of the CORE-MATH `acosh.wc` hard cases (commit
//! `40ce9e92`) with the published worst cases of Lefèvre and Muller's
//! Table 15 (2003) and the Handbook of Floating-Point Arithmetic's
//! Table 12.14 (2010), against results decided by an independent
//! multiple-precision evaluation.

use crate::logp1_acosh_cases::{ACOSH_HARD, ACOSH_SEAMS};
use elementa::f64::acosh;

const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

fn check(x_bits: u64, want_bits: u64) {
    let got = acosh(f64::from_bits(x_bits)).to_bits();
    assert_eq!(
        got, want_bits,
        "acosh({x_bits:#018X}) = {got:#018X}, want {want_bits:#018X}"
    );
}

#[test]
fn acosh_nan_inputs_give_the_canonical_nan() {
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
fn acosh_below_one_is_the_canonical_nan() {
    for bits in [
        0x3FEF_FFFF_FFFF_FFFF_u64, // the double below 1
        0x0000_0000_0000_0000,     // +0
        0x8000_0000_0000_0000,     // -0
        0x0000_0000_0000_0001,     // the least subnormal
        0xBFF0_0000_0000_0000,     // -1
        0xFFF0_0000_0000_0000,     // -inf
        0xFFEF_FFFF_FFFF_FFFF,     // -MAX
    ] {
        check(bits, CANONICAL_NAN);
    }
}

#[test]
fn acosh_one_and_infinity() {
    check(0x3FF0_0000_0000_0000, 0x0000_0000_0000_0000); // acosh(1) = +0
    check(0x7FF0_0000_0000_0000, 0x7FF0_0000_0000_0000); // acosh(+inf) = +inf
}

#[test]
fn acosh_seams_match_the_oracle() {
    for &(x, want) in &ACOSH_SEAMS {
        check(x, want);
    }
}

#[test]
fn acosh_hard_cases_from_the_published_data() {
    for &(x, want) in &ACOSH_HARD {
        check(x, want);
    }
    // The published tables' cases, by name: Table 12.14's four (runs 61,
    // 61, 63, and 64) and Table 15's first (55).
    check(0x40C2_97DE_35D0_2E90, 0x4023_B562_D265_1A5D);
    check(0x4549_1EC4_412C_344F, 0x404E_07E7_1BFC_F06F);
    check(0x4F3C_9081_0D35_4618, 0x4065_4CD1_FEA7_663A);
    check(0x6A46_2A88_6136_29B6, 0x407D_6479_EBA7_C971);
    check(0x3FF9_EFDC_A62B_700A, 0x3FF1_04B6_48F1_13A1);
}
