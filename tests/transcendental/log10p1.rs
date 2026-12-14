// tests/transcendental/log10p1.rs

//! The shipped tests for `log10p1`: special values, every exact case
//! 10ᵏ − 1 with its neighbors, the analytic cases ±2⁻¹⁰⁷⁴ and ±2⁻¹⁰⁷³, the 32
//! doubles on each side of every threshold and switch, and a selection of
//! the CORE-MATH `log10p1.wc` hard cases (commit `48b66d27`) with the tiny
//! ranges' named cases, against results decided by an independent
//! multiple-precision evaluation.

use crate::logp1_acosh_cases::{LOG10P1_EXACT, LOG10P1_HARD, LOG10P1_SEAMS};
use elementa::f64::log10p1;

const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

fn check(x_bits: u64, want_bits: u64) {
    let got = log10p1(f64::from_bits(x_bits)).to_bits();
    assert_eq!(
        got, want_bits,
        "log10p1({x_bits:#018X}) = {got:#018X}, want {want_bits:#018X}"
    );
}

#[test]
fn log10p1_nan_inputs_give_the_canonical_nan() {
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
fn log10p1_zero_keeps_its_sign() {
    check(0x0000_0000_0000_0000, 0x0000_0000_0000_0000);
    check(0x8000_0000_0000_0000, 0x8000_0000_0000_0000);
}

#[test]
fn log10p1_domain_edges() {
    check(0xBFF0_0000_0000_0000, 0xFFF0_0000_0000_0000); // log10p1(-1) = -inf
    check(0xBFF0_0000_0000_0001, CANONICAL_NAN); // below -1
    check(0xFFF0_0000_0000_0000, CANONICAL_NAN); // -inf
    check(0xFFEF_FFFF_FFFF_FFFF, CANONICAL_NAN); // -MAX
    check(0x7FF0_0000_0000_0000, 0x7FF0_0000_0000_0000); // +inf
}

#[test]
fn log10p1_exact_cases_are_integers() {
    let mut p = 1.0_f64;
    for k in 1..=15_i32 {
        p *= 10.0; // exact: 10^k < 2^53
        check((p - 1.0).to_bits(), f64::from(k).to_bits());
    }
    for &(x, want) in &LOG10P1_EXACT {
        check(x, want);
    }
}

#[test]
fn log10p1_least_subnormals_round_analytically() {
    // x log10(e) is 0.434 and 0.869 of the least subnormal.
    check(0x0000_0000_0000_0001, 0x0000_0000_0000_0000);
    check(0x8000_0000_0000_0001, 0x8000_0000_0000_0000);
    check(0x0000_0000_0000_0002, 0x0000_0000_0000_0001);
    check(0x8000_0000_0000_0002, 0x8000_0000_0000_0001);
}

#[test]
fn log10p1_seams_match_the_oracle() {
    for &(x, want) in &LOG10P1_SEAMS {
        check(x, want);
    }
}

#[test]
fn log10p1_hard_cases_from_the_published_data() {
    for &(x, want) in &LOG10P1_HARD {
        check(x, want);
    }
    // The file's deepest case (68 identical bits), its deepest subnormal
    // result (56), and the searched range's deepest significand (50), by name.
    check(0x5ACE_12D6_6744_FF81, 0x4060_2D4F_5372_9E45);
    check(0x0000_CEE4_5A2B_3239, 0x0000_59DA_203B_7828);
    check(0x0032_9684_19E1_831F, 0x0020_2531_CAAF_9730);
    check(0xB90D_181C_AE13_1004, 0xB8F9_4559_10B9_CB40);
}
