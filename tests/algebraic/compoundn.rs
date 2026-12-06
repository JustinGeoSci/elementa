// tests/algebraic/compoundn.rs

//! The shipped tests for `empirical::compoundn`: every special-value row,
//! n = 1 as one addition with its ties, both sides of the tiny rule's edge,
//! the agreement with `pown` wherever 1 + x is a double (the published
//! worst cases and the tie 3³⁴ included), the coarse range on a base just
//! below a power of two, the exact regime's edges, x just above −1, x at
//! the top of the range, the largest and most negative n, and bases that
//! need more than 53 bits.

use elementa::f64::empirical::{compoundn, pown};

const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;
const INF: u64 = 0x7FF0_0000_0000_0000;
const ONE: u64 = 0x3FF0_0000_0000_0000;
const SIGN: u64 = 1 << 63;

/// Named cases: (x's bits, n, the correctly rounded (1 + x)ⁿ's bits).
const CASES: [(u64, i64, u64); 82] = [
    // The tiny rule at its edge, |n|·|x| = 2⁻⁵⁴ or just below: 1.
    (0x3C80_0000_0000_0000, 2, 0x3FF0_0000_0000_0000),
    (0x3C80_0000_0000_0000, -2, 0x3FF0_0000_0000_0000),
    (0xBC80_0000_0000_0000, 2, 0x3FF0_0000_0000_0000),
    (0xBC80_0000_0000_0000, -2, 0x3FF0_0000_0000_0000),
    (0x3C75_5555_5555_5555, 3, 0x3FF0_0000_0000_0000),
    (0x3C75_5555_5555_5555, -3, 0x3FF0_0000_0000_0000),
    (0xBC75_5555_5555_5555, 3, 0x3FF0_0000_0000_0000),
    (0xBC75_5555_5555_5555, -3, 0x3FF0_0000_0000_0000),
    (0x3A10_0000_0000_0000, 1 << 40, 0x3FF0_0000_0000_0000),
    (0x3A10_0000_0000_0000, -(1 << 40), 0x3FF0_0000_0000_0000),
    (0xBA10_0000_0000_0000, 1 << 40, 0x3FF0_0000_0000_0000),
    (0xBA10_0000_0000_0000, -(1 << 40), 0x3FF0_0000_0000_0000),
    // One double past the edge: no longer the rule, and the result leaves 1 where the exact value says so.
    (0x3C80_0000_0000_0001, 2, 0x3FF0_0000_0000_0000),
    (0x3C80_0000_0000_0001, -2, 0x3FEF_FFFF_FFFF_FFFF),
    (0xBC80_0000_0000_0001, 2, 0x3FEF_FFFF_FFFF_FFFF),
    (0xBC80_0000_0000_0001, -2, 0x3FF0_0000_0000_0000),
    (0x3C75_5555_5555_5556, 3, 0x3FF0_0000_0000_0000),
    (0x3C75_5555_5555_5556, -3, 0x3FEF_FFFF_FFFF_FFFF),
    (0xBC75_5555_5555_5556, 3, 0x3FEF_FFFF_FFFF_FFFF),
    (0xBC75_5555_5555_5556, -3, 0x3FF0_0000_0000_0000),
    (0x3A10_0000_0000_0001, 1 << 40, 0x3FF0_0000_0000_0000),
    (0x3A10_0000_0000_0001, -(1 << 40), 0x3FEF_FFFF_FFFF_FFFF),
    (0xBA10_0000_0000_0001, 1 << 40, 0x3FEF_FFFF_FFFF_FFFF),
    (0xBA10_0000_0000_0001, -(1 << 40), 0x3FF0_0000_0000_0000),
    // Twice the edge, |n|·|x| near 2⁻⁵³: (1 + x)ⁿ crosses a midpoint beside 1, so the result is a neighbor of 1.
    (0x3C90_0000_0000_0000, 2, 0x3FF0_0000_0000_0001),
    (0x3C90_0000_0000_0000, -2, 0x3FEF_FFFF_FFFF_FFFF),
    (0xBC90_0000_0000_0000, 2, 0x3FEF_FFFF_FFFF_FFFF),
    (0xBC90_0000_0000_0000, -2, 0x3FF0_0000_0000_0001),
    (0x3C85_5555_5555_5555, 3, 0x3FF0_0000_0000_0000),
    (0x3C85_5555_5555_5555, -3, 0x3FEF_FFFF_FFFF_FFFF),
    (0xBC85_5555_5555_5555, 3, 0x3FEF_FFFF_FFFF_FFFF),
    (0xBC85_5555_5555_5555, -3, 0x3FF0_0000_0000_0001),
    (0x3A20_0000_0000_0000, 1 << 40, 0x3FF0_0000_0000_0001),
    (0x3A20_0000_0000_0000, -(1 << 40), 0x3FEF_FFFF_FFFF_FFFF),
    (0xBA20_0000_0000_0000, 1 << 40, 0x3FEF_FFFF_FFFF_FFFF),
    (0xBA20_0000_0000_0000, -(1 << 40), 0x3FF0_0000_0000_0001),
    // x = 1 − 2⁻⁵³: s = 2 with t < 0, so 1 + x lies below 2. The coarse range must use the exponent of 1 + x, not s's: n = 1024 is finite and n = −1075 is the least subnormal.
    (0x3FEF_FFFF_FFFF_FFFF, 1023, 0x7FDF_FFFF_FFFF_FE01),
    (0x3FEF_FFFF_FFFF_FFFF, 1024, 0x7FEF_FFFF_FFFF_FE00),
    (0x3FEF_FFFF_FFFF_FFFF, 1025, 0x7FF0_0000_0000_0000),
    (0x3FEF_FFFF_FFFF_FFFF, -1074, 0x0000_0000_0000_0001),
    (0x3FEF_FFFF_FFFF_FFFF, -1075, 0x0000_0000_0000_0001),
    (0x3FEF_FFFF_FFFF_FFFF, -1076, 0x0000_0000_0000_0000),
    // The exact regime's edges for b = 54 (x = 3·2⁻⁵³, 1 + x = (2⁵³ + 3)·2⁻⁵³).
    (0x3CB8_0000_0000_0000, 37, 0x3FF0_0000_0000_0038),
    (0x3CB8_0000_0000_0000, 38, 0x3FF0_0000_0000_0039),
    (0x3CB8_0000_0000_0000, 39, 0x3FF0_0000_0000_003B),
    (0x3CB8_0000_0000_0000, -36, 0x3FEF_FFFF_FFFF_FF94),
    (0x3CB8_0000_0000_0000, -37, 0x3FEF_FFFF_FFFF_FF91),
    (0x3CB8_0000_0000_0000, -38, 0x3FEF_FFFF_FFFF_FF8E),
    // x = −1 + 2⁻⁵³: 1 + x = 2⁻⁵³ exactly, through pown.
    (0xBFEF_FFFF_FFFF_FFFF, 2, 0x3950_0000_0000_0000),
    (0xBFEF_FFFF_FFFF_FFFF, 20, 0x0000_0000_0000_4000),
    (0xBFEF_FFFF_FFFF_FFFF, 21, 0x0000_0000_0000_0000),
    (0xBFEF_FFFF_FFFF_FFFF, -2, 0x4690_0000_0000_0000),
    (0xBFEF_FFFF_FFFF_FFFF, -19, 0x7EE0_0000_0000_0000),
    (0xBFEF_FFFF_FFFF_FFFF, -20, 0x7FF0_0000_0000_0000),
    // x at the top of the range.
    (0x7FEF_FFFF_FFFF_FFFF, 1, 0x7FEF_FFFF_FFFF_FFFF),
    (0x7FEF_FFFF_FFFF_FFFF, -1, 0x0004_0000_0000_0000),
    (0x7FEF_FFFF_FFFF_FFFF, 2, 0x7FF0_0000_0000_0000),
    (0x7FEF_FFFF_FFFF_FFFF, -2, 0x0000_0000_0000_0000),
    // x = 2¹⁰²³ + 2⁹⁷¹ (t = 1, a low part of 2⁻¹⁰²³ after scaling) and x = 2¹⁰²³ (an exact base), n = −1: subnormal results.
    (0x7FE0_0000_0000_0001, -1, 0x0008_0000_0000_0000),
    (0x7FE0_0000_0000_0000, -1, 0x0008_0000_0000_0000),
    // The largest and most negative n, and 2⁶² + 1, on small x of both signs.
    (0x3C30_0000_0000_0000, i64::MAX, 0x40A7_49EA_7D47_0C6E),
    (0x3C30_0000_0000_0000, i64::MIN, 0x3F35_FC21_0410_27AD),
    (0x3C30_0000_0000_0000, (1 << 62) + 1, 0x404B_4C90_2E27_3A58),
    (0xBC30_0000_0000_0000, i64::MAX, 0x3F35_FC21_0410_27AD),
    (0xBC30_0000_0000_0000, i64::MIN, 0x40A7_49EA_7D47_0C6E),
    (0xBC30_0000_0000_0000, (1 << 62) + 1, 0x3F92_C155_B821_3CF4),
    (0x3C28_0000_0000_0000, i64::MAX, 0x4079_36DC_5690_C08F),
    (0x3C28_0000_0000_0000, i64::MIN, 0x3F64_4E51_F113_D4D6),
    (0x3C28_0000_0000_0000, (1 << 62) + 1, 0x4034_15E5_BF6F_B106),
    (0xBC28_0000_0000_0000, i64::MAX, 0x3F64_4E51_F113_D4D6),
    (0xBC28_0000_0000_0000, i64::MIN, 0x4079_36DC_5690_C08F),
    (0xBC28_0000_0000_0000, (1 << 62) + 1, 0x3FA9_7DB0_CCCE_B0AF),
    // Inexact bases: 1 + x needs more than 53 bits.
    (0x3FB9_9999_9999_999A, 10, 0x4004_BFFC_0C03_0239),
    (0x3FB9_9999_9999_999A, -10, 0x3FD8_ACBD_C2D2_B1CA),
    (0x3FB9_9999_9999_999A, 300, 0x4283_0A90_161E_E33B),
    (0xBFD3_3333_3333_3333, 500, 0x2FDA_3C20_42B1_9636),
    (0x3DDB_7CDF_D9D7_BDBB, 1_000_000_007, 0x3FF1_AEC7_B38E_C947),
    (0xBDDB_7CDF_D9D7_BDBB, -1_000_000_007, 0x3FF1_AEC7_B38F_8BB3),
    (0x3FA9_9999_9999_999A, 7000, 0x5EBA_73AA_A98E_40CF),
    (0x4328_DE76_816D_8002, 3, 0x499E_0A53_72EA_4127),
    (0x4340_0000_0000_0001, -5, 0x2F5F_FFFF_FFFF_FFF1),
    (0x3E14_0000_0000_0000, 1 << 35, 0x438A_220D_2F44_25C2),
];

fn check(x_bits: u64, n: i64, want: u64) {
    let got = compoundn(f64::from_bits(x_bits), n).to_bits();
    assert_eq!(
        got, want,
        "compoundn({x_bits:#018X}, {n}) = {got:#018X}, want {want:#018X}"
    );
}

/// 2ᵏ as a double, for |k| ≤ 1022.
fn two_pow(k: i64) -> f64 {
    f64::from_bits(u64::try_from(k + 1023).expect("in range") << 52)
}

const NS: [i64; 9] = [0, 1, -1, 2, -2, 3, -3, i64::MAX, i64::MIN];

#[test]
fn compoundn_zero_exponent_gives_one_on_the_domain_and_for_nan() {
    for x in [
        0_u64,
        SIGN,
        INF,
        0xBFF0_0000_0000_0000, // −1
        0x0000_0000_0000_0001,
        0x7FEF_FFFF_FFFF_FFFF,
        CANONICAL_NAN,
        0x7FF4_0000_0000_BEEF,
        0xFFF8_0000_0000_0001,
    ] {
        check(x, 0, ONE);
    }
}

#[test]
fn compoundn_follows_annex_f_off_the_general_path() {
    // x < −1, −∞ included: the canonical NaN for every n, 0 included.
    for x in [
        0xBFF0_0000_0000_0001_u64,
        0xC000_0000_0000_0000,
        INF | SIGN,
        0xFFEF_FFFF_FFFF_FFFF,
    ] {
        for n in NS {
            check(x, n, CANONICAL_NAN);
        }
    }
    // NaN with n ≠ 0: the canonical NaN, whatever the payload.
    for x in [CANONICAL_NAN, 0x7FF4_0000_0000_BEEF, 0xFFF8_0000_0000_0001] {
        for n in &NS[1..] {
            check(x, *n, CANONICAL_NAN);
        }
    }
    // −1: +∞ for n < 0, +0 for n > 0. +∞: +∞ for n > 0, +0 for n < 0.
    // ±0: 1.
    for n in &NS[1..] {
        let pos = *n > 0;
        check(0xBFF0_0000_0000_0000, *n, if pos { 0 } else { INF });
        check(INF, *n, if pos { INF } else { 0 });
        check(0, *n, ONE);
        check(SIGN, *n, ONE);
    }
}

#[test]
fn compoundn_n_one_is_the_one_addition() {
    // Including the ties 1 + 2⁻⁵³ (to 1) and 1 + 3·2⁻⁵³ (to 1 + 2⁻⁵¹).
    for x in [
        two_pow(-53),
        3.0 * two_pow(-53),
        -two_pow(-54),
        0.1,
        -0.3,
        1e300,
        5e-324,
        f64::MAX,
        two_pow(53) + 2.0,
    ] {
        assert_eq!(compoundn(x, 1).to_bits(), (1.0 + x).to_bits(), "x = {x:e}");
    }
    assert_eq!(compoundn(two_pow(-53), 1).to_bits(), ONE);
    assert_eq!(
        compoundn(3.0 * two_pow(-53), 1).to_bits(),
        (1.0 + two_pow(-51)).to_bits()
    );
}

#[test]
fn compoundn_named_cases_are_correctly_rounded() {
    for (x, n, want) in CASES {
        check(x, n, want);
    }
}

#[test]
fn compoundn_agrees_with_pown_when_the_base_is_a_double() {
    // x = k·2⁻⁸ in (−1, 8): 1 + x is a double; and x in [−1, −1/2] at full
    // precision, exact by Sterbenz's lemma.
    let mut xs = Vec::new();
    for k in -255_i32..2048 {
        if k != 0 {
            xs.push(f64::from(k) * two_pow(-8));
        }
    }
    for k in 1_u64..200 {
        xs.push(f64::from_bits(
            0xBFE0_0000_0000_0000 + k * 0x0000_1234_5678_9AB7 % (1 << 52),
        ));
    }
    for x in xs {
        assert_eq!(
            ((1.0 + x) - 1.0).to_bits(),
            x.to_bits(),
            "x = {x:e} must have an exact base"
        );
        for n in -40_i64..=40 {
            assert_eq!(
                compoundn(x, n).to_bits(),
                pown(1.0 + x, n).to_bits(),
                "x = {x:e}, n = {n}"
            );
        }
    }
}

#[test]
fn compoundn_hard_cases_go_through_pown() {
    // The published worst cases for n = 458 and n = 952 lie in [1, 2), so
    // x = case − 1 is exact and 1 + x is the case itself.
    for (case, n, want) in [
        (0x3FF0_F38C_FAAC_B71A_u64, 458, 0x4251_F0B0_876B_A026_u64),
        (0x3FF5_C692_02D4_6821, 952, 0x5A63_B993_E08A_AD27),
    ] {
        let x = f64::from_bits(case) - 1.0;
        check(x.to_bits(), n, want);
        assert_eq!(
            compoundn(x, n).to_bits(),
            pown(f64::from_bits(case), n).to_bits()
        );
    }
    // 3³⁴ is a midpoint between doubles; it rounds to even.
    check(2.0_f64.to_bits(), 34, 0x434D_9FE7_7988_1944);
}
