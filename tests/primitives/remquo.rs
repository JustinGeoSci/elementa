// tests/primitives/remquo.rs

//! `remquo`: the IEEE remainder with the low quotient bits, exact cases.

use elementa::f64::remquo;

#[track_caller]
fn assert_pair(x: f64, y: f64, expected_r: u64, expected_q: i32) {
    let (r, q) = remquo(x, y);
    let got = r.to_bits();
    assert!(
        got == expected_r,
        "remainder: got 0x{got:016x}, expected 0x{expected_r:016x}"
    );
    assert!(q == expected_q, "quotient: got {q}, expected {expected_q}");
}

#[test]
fn remquo_nan_results_store_a_zero_quotient() {
    assert_pair(
        f64::from_bits(0x7FF8_0000_0000_BEEF),
        1.0,
        0x7FF8_0000_0000_0000,
        0,
    );
    assert_pair(f64::INFINITY, 2.0, 0x7FF8_0000_0000_0000, 0);
    assert_pair(1.0, 0.0, 0x7FF8_0000_0000_0000, 0);
}

#[test]
fn remquo_pass_through_cases_store_the_true_zero_quotient() {
    assert_pair(-0.0, 3.0, (-0.0f64).to_bits(), 0);
    assert_pair(5.5, f64::INFINITY, 5.5f64.to_bits(), 0);
}

#[test]
fn remquo_reports_the_nearest_quotient_not_the_truncated_one() {
    // 5.5/2 truncates to 2 but the nearest integer is 3: the quotient must
    // come from the same n the remainder is built from.
    assert_pair(5.5, 2.0, (-0.5f64).to_bits(), 3);
}

#[test]
fn remquo_tie_quotients_are_even() {
    assert_pair(5.0, 2.0, 1.0f64.to_bits(), 2);
    assert_pair(7.0, 2.0, (-1.0f64).to_bits(), 4);
}

#[test]
fn remquo_adjacent_exponent_quotient_is_one() {
    assert_pair(3.0, 4.0, (-1.0f64).to_bits(), 1);
}

#[test]
fn remquo_quotient_takes_the_sign_of_the_ratio() {
    assert_pair(-5.0, 2.0, (-1.0f64).to_bits(), -2);
    assert_pair(5.0, -2.0, 1.0f64.to_bits(), -2);
    assert_pair(-5.0, -2.0, (-1.0f64).to_bits(), 2);
}

#[test]
fn remquo_quotient_keeps_exactly_31_bits() {
    // x = 2^31·y: the true quotient's low 31 bits are zero, so the stored
    // value is 0 even though n = 2^31 is not.
    assert_pair(
        f64::from_bits(0x41E0_0000_0000_0000),
        1.0,
        0.0f64.to_bits(),
        0,
    );
    // x = (2^31 − 1)·y: the largest storable quotient survives whole.
    assert_pair(
        f64::from_bits(0x41DF_FFFF_FFC0_0000),
        1.0,
        0.0f64.to_bits(),
        i32::MAX,
    );
}
