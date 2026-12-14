// tests/transcendental/powr.rs

//! The shipped tests for `empirical::powr`: every special value, with both
//! zeros and NaNs with payloads; the inputs where `pow` differs, checked
//! against `pow` to show the difference; and powr = pow, bit for bit and
//! against the correctly rounded value, on every positive-x row of `pow`'s
//! case data (the exact and midpoint families, the overflow and underflow
//! seams, the published hard cases), on integer y from −40 to 40, on
//! y = ±1/2, and on |y| at and above 2⁶³.

use elementa::f64::empirical::{pow, pown, powr};
use elementa::f64::{rsqrt, sqrt};

use crate::pow_cases::{POW_FAMILIES, POW_HARD, POW_SEAMS};

const NAN: u64 = 0x7FF8_0000_0000_0000;
const INF: u64 = 0x7FF0_0000_0000_0000;
const NEG_INF: u64 = 0xFFF0_0000_0000_0000;
const ONE: u64 = 0x3FF0_0000_0000_0000;
const NEG_ZERO: u64 = 0x8000_0000_0000_0000;

/// (x bits, y bits, result bits), one or more rows per special value.
const SPECIAL: [(u64, u64, u64); 44] = [
    // A NaN argument, payloads and signs included.
    (NAN, 0, NAN),
    (NAN, NEG_ZERO, NAN),
    (0x7FF0_0000_0000_0001, ONE, NAN),
    (0xFFF8_0000_0000_0123, 0x4000_0000_0000_0000, NAN),
    (ONE, NAN, NAN),
    (ONE, 0xFFF8_0000_0000_0042, NAN),
    (0, 0x7FF4_0000_0000_0000, NAN),
    (0x4000_0000_0000_0000, NAN, NAN),
    // x < 0, -inf included, under every class of y.
    (0xBFF0_0000_0000_0000, 0, NAN),
    (0xBFF0_0000_0000_0000, INF, NAN),
    (0xC000_0000_0000_0000, 0x4000_0000_0000_0000, NAN),
    (0xC000_0000_0000_0000, 0x4008_0000_0000_0000, NAN),
    (0xC000_0000_0000_0000, 0x3FE0_0000_0000_0000, NAN),
    (0x8000_0000_0000_0001, ONE, NAN),
    (NEG_INF, 0x4008_0000_0000_0000, NAN),
    (NEG_INF, 0xC008_0000_0000_0000, NAN),
    (NEG_INF, 0, NAN),
    // +-0 under +-0.
    (0, 0, NAN),
    (0, NEG_ZERO, NAN),
    (NEG_ZERO, 0, NAN),
    (NEG_ZERO, NEG_ZERO, NAN),
    // +-0 under y < 0 (-inf included): +inf, never -inf.
    (0, 0xC008_0000_0000_0000, INF),
    (NEG_ZERO, 0xC008_0000_0000_0000, INF),
    (NEG_ZERO, 0xBFF0_0000_0000_0000, INF),
    (NEG_ZERO, 0xBFE0_0000_0000_0000, INF),
    (NEG_ZERO, NEG_INF, INF),
    // +-0 under y > 0 (+inf included): +0, never -0.
    (0, 0x4008_0000_0000_0000, 0),
    (NEG_ZERO, 0x4008_0000_0000_0000, 0),
    (NEG_ZERO, ONE, 0),
    (NEG_ZERO, INF, 0),
    // +inf.
    (INF, 0, NAN),
    (INF, NEG_ZERO, NAN),
    (INF, 0xC004_0000_0000_0000, 0),
    (INF, 0x4004_0000_0000_0000, INF),
    // +1.
    (ONE, INF, NAN),
    (ONE, NEG_INF, NAN),
    (ONE, 0xC01E_0000_0000_0000, ONE),
    (ONE, 0x7FEF_FFFF_FFFF_FFFF, ONE),
    // Finite x > 0 under +-0.
    (0x4008_0000_0000_0000, 0, ONE),
    (0x0000_0000_0000_0001, NEG_ZERO, ONE),
    // The limits under +-inf.
    (0x3FE0_0000_0000_0000, INF, 0),
    (0x3FE0_0000_0000_0000, NEG_INF, INF),
    (0x4000_0000_0000_0000, INF, INF),
    (0x7FEF_FFFF_FFFF_FFFF, NEG_INF, 0),
];

#[test]
fn powr_special_values_match_the_table() {
    for (x, y, want) in SPECIAL {
        let got = powr(f64::from_bits(x), f64::from_bits(y)).to_bits();
        assert_eq!(
            got, want,
            "powr({x:#018X}, {y:#018X}) = {got:#018X}, want {want:#018X}"
        );
    }
}

/// Every input where powr and pow disagree, with both results.
#[test]
fn powr_differs_from_pow_where_the_standard_says() {
    // (x, y, powr, pow)
    let rows: [(u64, u64, u64, u64); 12] = [
        (NAN, 0, NAN, ONE),
        (ONE, NAN, NAN, ONE),
        (0, 0, NAN, ONE),
        (NEG_ZERO, NEG_ZERO, NAN, ONE),
        (INF, 0, NAN, ONE),
        (ONE, INF, NAN, ONE),
        (ONE, NEG_INF, NAN, ONE),
        (
            0xC000_0000_0000_0000,
            0x4000_0000_0000_0000,
            NAN,
            0x4010_0000_0000_0000,
        ),
        (
            0xC000_0000_0000_0000,
            0x4008_0000_0000_0000,
            NAN,
            0xC020_0000_0000_0000,
        ),
        (NEG_INF, 0x4008_0000_0000_0000, NAN, NEG_INF),
        (NEG_ZERO, 0xC008_0000_0000_0000, INF, NEG_INF),
        (NEG_ZERO, 0x4008_0000_0000_0000, 0, NEG_ZERO),
    ];
    for (x, y, want_powr, want_pow) in rows {
        let (xf, yf) = (f64::from_bits(x), f64::from_bits(y));
        assert_eq!(
            powr(xf, yf).to_bits(),
            want_powr,
            "powr({x:#018X}, {y:#018X})"
        );
        assert_eq!(pow(xf, yf).to_bits(), want_pow, "pow({x:#018X}, {y:#018X})");
    }
}

/// powr against the correctly rounded value, and against pow, on every row
/// of `pow`'s case data with x > 0 finite and y finite: there the two
/// functions are the same number (and both are 1 at y = ±0 and x = 1).
fn check_positive_rows(name: &str, rows: &[(u64, u64, u64)]) -> usize {
    let mut used = 0;
    let bad: Vec<String> = rows
        .iter()
        .filter(|&&(x, y, _)| x != 0 && x < INF && y & !(1 << 63) < INF)
        .filter_map(|&(x, y, want)| {
            used += 1;
            let got = powr(f64::from_bits(x), f64::from_bits(y)).to_bits();
            let pow_got = pow(f64::from_bits(x), f64::from_bits(y)).to_bits();
            (got != want || got != pow_got)
                .then(|| format!("powr({x:#018X}, {y:#018X}) = {got:#018X}, want {want:#018X}"))
        })
        .collect();
    assert!(
        bad.is_empty(),
        "{name}: {} wrong, first: {:?}",
        bad.len(),
        &bad[..bad.len().min(4)]
    );
    used
}

#[test]
fn powr_equals_pow_on_the_case_data_for_positive_x() {
    assert!(check_positive_rows("families", &POW_FAMILIES) > 1_000);
    assert!(check_positive_rows("seams", &POW_SEAMS) > 500);
    assert!(check_positive_rows("hard cases", &POW_HARD) > 1_000);
}

#[test]
fn powr_integer_y_agrees_with_pown() {
    let bases = [3.0, 0.75, 1.0 + 1.0 / 1_073_741_824.0, 1.0e-5, 7.0e10];
    for x in bases {
        for n in (-40_i32..=40).filter(|&n| n != 0) {
            let got = powr(x, f64::from(n)).to_bits();
            let want = pown(x, i64::from(n)).to_bits();
            assert_eq!(
                got, want,
                "powr({x:e}, {n}) = {got:#018X}, pown gives {want:#018X}"
            );
        }
    }
}

#[test]
fn powr_half_powers_agree_with_sqrt_and_rsqrt() {
    let mut x = 1.0e-300;
    while x < 1.0e300 {
        assert_eq!(
            powr(x, 0.5).to_bits(),
            sqrt(x).to_bits(),
            "powr({x:e}, 1/2)"
        );
        assert_eq!(
            powr(x, -0.5).to_bits(),
            rsqrt(x).to_bits(),
            "powr({x:e}, -1/2)"
        );
        x *= 1.37e7;
    }
}

#[test]
fn powr_huge_y_settles_by_sign() {
    let two63 = 9_223_372_036_854_775_808.0;
    for (x, y, want) in [
        (0.75, two63, 0.0),
        (0.75, -two63, f64::INFINITY),
        (1.0 + f64::EPSILON, two63, f64::INFINITY),
        (1.0 + f64::EPSILON, -1.0e300, 0.0),
        (1.0 - f64::EPSILON / 2.0, 1.0e300, 0.0),
    ] {
        assert_eq!(powr(x, y).to_bits(), want.to_bits(), "powr({x:e}, {y:e})");
        assert_eq!(
            powr(x, y).to_bits(),
            pow(x, y).to_bits(),
            "powr({x:e}, {y:e})"
        );
    }
}
