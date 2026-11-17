// tests/primitives/ldexp.rs

//! `ldexp`: explicit bit-exact cases, concentrated where rounding happens —
//! the subnormal range — and at the overflow boundary.

use elementa::f64::ldexp;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

const MIN_SUBNORMAL: u64 = 0x0000_0000_0000_0001;
const MIN_NORMAL: u64 = 0x0010_0000_0000_0000;

#[test]
fn nan_is_canonicalized_by_ldexp() {
    assert_bits(
        ldexp(f64::from_bits(0x7FF8_0000_0000_BEEF), 5),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn zero_and_infinity_are_fixed_points() {
    assert_bits(ldexp(0.0, 7), 0.0f64.to_bits());
    assert_bits(ldexp(-0.0, -7), (-0.0f64).to_bits());
    assert_bits(ldexp(f64::INFINITY, -1000), f64::INFINITY.to_bits());
    assert_bits(ldexp(f64::NEG_INFINITY, -9), f64::NEG_INFINITY.to_bits());
}

#[test]
fn scaling_by_zero_returns_x() {
    assert_bits(ldexp(1.5, 0), 1.5f64.to_bits());
}

#[test]
fn exact_scaling_to_the_largest_binade() {
    // 1·2^1023 is the largest power of two: exact, no rounding.
    assert_bits(ldexp(1.0, 1023), 0x7FE0_0000_0000_0000);
}

#[test]
fn overflow_at_the_exponent_boundary() {
    // 1·2^1024 is the first power of two past the finite range.
    assert_bits(ldexp(1.0, 1024), f64::INFINITY.to_bits());
    assert_bits(ldexp(-1.0, 1024), f64::NEG_INFINITY.to_bits());
    assert_bits(ldexp(f64::MAX, 1), f64::INFINITY.to_bits());
}

#[test]
fn exact_scaling_to_the_smallest_subnormal() {
    assert_bits(ldexp(1.0, -1074), MIN_SUBNORMAL);
}

#[test]
fn tie_at_half_the_smallest_subnormal_goes_to_even_zero() {
    // 1·2^−1075 is exactly halfway between 0 and 2^−1074; the even
    // neighbor is 0.
    assert_bits(ldexp(1.0, -1075), 0.0f64.to_bits());
    assert_bits(ldexp(-1.0, -1075), (-0.0f64).to_bits());
}

#[test]
fn three_quarters_of_the_quantum_rounds_up() {
    // 1.5·2^−1075 = 0.75·2^−1074 is above the halfway point, so it rounds
    // up to the smallest subnormal rather than down to zero. This is the
    // last exponent whose result can still be nonzero.
    assert_bits(ldexp(1.5, -1075), MIN_SUBNORMAL);
    assert_bits(ldexp(-1.5, -1075), 0x8000_0000_0000_0001);
}

#[test]
fn below_half_the_quantum_vanishes_with_the_sign_kept() {
    assert_bits(ldexp(1.0, -1076), 0.0f64.to_bits());
    assert_bits(ldexp(-1.999_999, -1076), (-0.0f64).to_bits());
    assert_bits(ldexp(1.0, i32::MIN), 0.0f64.to_bits());
}

#[test]
fn tie_in_the_subnormal_range_carries_into_the_smallest_normal() {
    // x with an all-ones significand, scaled so the exact value is
    // (2^53 − 1)·2^−1075: exactly halfway between the largest subnormal
    // and the smallest normal. The normal side has the even significand.
    let all_ones = f64::from_bits(0x3FFF_FFFF_FFFF_FFFF);
    assert_bits(ldexp(all_ones, -1023), MIN_NORMAL);
}

#[test]
fn round_down_in_the_subnormal_range() {
    // (2^52 + 1)·2^−52, scaled by 2^−1074: the exact value is
    // (2^52 + 1)·2^−1126, whose low bit falls below the quantum and is
    // under the halfway point, so it rounds down to 2^−1074.
    let just_above_one = f64::from_bits(0x3FF0_0000_0000_0001);
    assert_bits(ldexp(just_above_one, -1074), MIN_SUBNORMAL);
}

#[test]
fn exponent_extremes_saturate() {
    assert_bits(
        ldexp(f64::from_bits(MIN_SUBNORMAL), i32::MAX),
        f64::INFINITY.to_bits(),
    );
    assert_bits(ldexp(f64::MAX, i32::MIN), 0.0f64.to_bits());
}
