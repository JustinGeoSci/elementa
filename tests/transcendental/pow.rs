// tests/transcendental/pow.rs

//! The shipped tests for `empirical::pow`: the special-value grid, integer y
//! from −40 to 40 against the integer power, y = ±1/2 against `sqrt` and
//! `rsqrt`, |y| at and above 2⁶³, the exact and midpoint families with
//! their neighbors (the tie at 2⁻¹⁰⁷⁵ among them), the doubles around each
//! overflow and underflow boundary, and a selection of the published
//! hard-case data.

use elementa::f64::empirical::{pow, pown};
use elementa::f64::{rsqrt, sqrt};

use crate::pow_cases::{POW_FAMILIES, POW_HARD, POW_SEAMS, POW_SPECIAL};

fn check_rows(name: &str, rows: &[(u64, u64, u64)]) {
    let bad: Vec<String> = rows
        .iter()
        .filter_map(|&(x, y, want)| {
            let got = pow(f64::from_bits(x), f64::from_bits(y)).to_bits();
            (got != want)
                .then(|| format!("pow({x:#018X}, {y:#018X}) = {got:#018X}, want {want:#018X}"))
        })
        .collect();
    assert!(
        bad.is_empty(),
        "{name}: {} wrong, first: {:?}",
        bad.len(),
        &bad[..bad.len().min(4)]
    );
}

#[test]
fn pow_special_grid_matches_the_case_table() {
    check_rows("special values", &POW_SPECIAL);
}

#[test]
fn pow_exact_and_midpoint_families_are_correctly_rounded() {
    check_rows("families", &POW_FAMILIES);
}

#[test]
fn pow_overflow_and_underflow_seams_are_correctly_rounded() {
    check_rows("seams", &POW_SEAMS);
}

#[test]
fn pow_published_hard_cases_are_correctly_rounded() {
    check_rows("hard cases", &POW_HARD);
}

#[test]
fn pow_integer_y_agrees_with_pown() {
    let bases = [
        3.0,
        -3.0,
        0.75,
        -1.5,
        1.0 + 1.0 / 1_073_741_824.0,
        1.0e-5,
        -7.0e10,
    ];
    for x in bases {
        for n in -40_i32..=40 {
            let got = pow(x, f64::from(n)).to_bits();
            let want = pown(x, i64::from(n)).to_bits();
            assert_eq!(
                got, want,
                "pow({x:e}, {n}) = {got:#018X}, pown gives {want:#018X}"
            );
        }
    }
}

#[test]
fn pow_half_powers_agree_with_sqrt_and_rsqrt() {
    let mut x = 1.0e-300;
    while x < 1.0e300 {
        assert_eq!(pow(x, 0.5).to_bits(), sqrt(x).to_bits(), "pow({x:e}, 1/2)");
        assert_eq!(
            pow(x, -0.5).to_bits(),
            rsqrt(x).to_bits(),
            "pow({x:e}, -1/2)"
        );
        x *= 1.37e7;
    }
    // pow(±0, 1/2) is +0, not sqrt(−0) = −0.
    assert_eq!(pow(-0.0, 0.5).to_bits(), 0);
    assert_eq!(pow(0.0, 0.5).to_bits(), 0);
    assert_eq!(pow(-0.0, -0.5).to_bits(), f64::INFINITY.to_bits());
}

#[test]
fn pow_huge_y_settles_by_sign() {
    let big = 9.3e18; // above 2^63, an even integer
    let rows: [(f64, f64, f64); 8] = [
        (0.75, big, 0.0),
        (0.75, -big, f64::INFINITY),
        (1.25, big, f64::INFINITY),
        (1.25, -big, 0.0),
        (-0.75, big, 0.0),
        (-1.25, big, f64::INFINITY),
        (-1.0, big, 1.0),
        (-1.0, -big, 1.0),
    ];
    for (x, y, want) in rows {
        assert_eq!(pow(x, y).to_bits(), want.to_bits(), "pow({x:e}, {y:e})");
    }
}

#[test]
fn pow_tie_at_half_the_least_subnormal_goes_to_even_zero() {
    let x = f64::from_bits((1023 - 430) << 52); // 2^-430
    assert_eq!(pow(x, 2.5).to_bits(), 0, "2^-1075 rounds to +0");
    let y = f64::from_bits(2.5_f64.to_bits() - 1);
    assert_eq!(pow(x, y).to_bits(), 1, "just above 2^-1075 rounds up");
    let x = f64::from_bits((1023 + 430) << 52); // 2^430
    assert_eq!(pow(x, -2.5).to_bits(), 0, "2^-1075 rounds to +0");
}
