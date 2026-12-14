// tests/transcendental/log2p1.rs

//! The shipped tests for `log2p1`: special values, every exact case 2ᵏ − 1
//! and every power of two from 2⁴⁸ up (2⁴⁹ up returns k) with their
//! neighbors, the 32 doubles on each side of every threshold and switch, and
//! a selection of the CORE-MATH `log2p1.wc` hard cases (commit `48b66d27`)
//! with the tiny ranges' named cases, against results decided by an
//! independent multiple-precision evaluation; and odd symmetry on the
//! deepest subnormal results.

use crate::logp1_acosh_cases::{LOG2P1_EXACT, LOG2P1_HARD, LOG2P1_SEAMS};
use elementa::f64::log2p1;

const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

fn check(x_bits: u64, want_bits: u64) {
    let got = log2p1(f64::from_bits(x_bits)).to_bits();
    assert_eq!(
        got, want_bits,
        "log2p1({x_bits:#018X}) = {got:#018X}, want {want_bits:#018X}"
    );
}

/// 2^k as a double, for |k| ≤ 1023.
fn pow2(k: i32) -> f64 {
    f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
}

#[test]
fn log2p1_nan_inputs_give_the_canonical_nan() {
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
fn log2p1_zero_keeps_its_sign() {
    check(0x0000_0000_0000_0000, 0x0000_0000_0000_0000);
    check(0x8000_0000_0000_0000, 0x8000_0000_0000_0000);
}

#[test]
fn log2p1_domain_edges() {
    check(0xBFF0_0000_0000_0000, 0xFFF0_0000_0000_0000); // log2p1(-1) = -inf
    check(0xBFF0_0000_0000_0001, CANONICAL_NAN); // below -1
    check(0xFFF0_0000_0000_0000, CANONICAL_NAN); // -inf
    check(0xFFEF_FFFF_FFFF_FFFF, CANONICAL_NAN); // -MAX
    check(0x7FF0_0000_0000_0000, 0x7FF0_0000_0000_0000); // +inf
    check(0x7FEF_FFFF_FFFF_FFFF, 0x4090_0000_0000_0000); // MAX: 1024
}

#[test]
fn log2p1_exact_cases_are_integers() {
    for k in -53..=53_i32 {
        if k != 0 {
            check((pow2(k) - 1.0).to_bits(), f64::from(k).to_bits());
        }
    }
    for &(x, want) in &LOG2P1_EXACT {
        check(x, want);
    }
}

#[test]
fn log2p1_powers_of_two_round_to_their_exponent_from_2_pow_49() {
    for k in 49..=1023_i32 {
        check(pow2(k).to_bits(), f64::from(k).to_bits());
    }
    // 2^48 is the last power of two whose value does not round to k: it
    // lies above 48 by more than half an ulp.
    check(0x42F0_0000_0000_0000, 0x4048_0000_0000_0001);
}

#[test]
fn log2p1_seams_match_the_oracle() {
    for &(x, want) in &LOG2P1_SEAMS {
        check(x, want);
    }
}

#[test]
fn log2p1_hard_cases_from_the_published_data() {
    for &(x, want) in &LOG2P1_HARD {
        check(x, want);
    }
    // The file's deepest case outside the interception (61 identical bits),
    // its deepest subnormal result (54), and the searched range's deepest
    // significand (52), by name.
    check(0xBAA0_05FB_A61A_5614, 0xBAA7_1DE9_18ED_E72E);
    check(0x0002_C316_A144_59D8, 0x0003_FC1C_E8B1_583F);
    check(0x001B_9EE2_4CAB_8270, 0x0023_EC90_8B76_B93D);
}

#[test]
fn log2p1_is_odd_on_the_deepest_tiny_cases() {
    for bits in [
        0x0002_C316_A144_59D8_u64, // a subnormal result, 54 identical bits
        0x0005_862D_4288_B3B0,     // a subnormal result, 53
        0x000B_0C5A_8511_6760,     // a subnormal result, 52
        0x001B_9EE2_4CAB_8270,     // the search's deepest, lowest binade
    ] {
        let x = f64::from_bits(bits);
        assert_eq!(
            log2p1(-x).to_bits(),
            (-log2p1(x)).to_bits(),
            "log2p1(-{x:e})"
        );
    }
}
