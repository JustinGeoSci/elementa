// tests/primitives/ulp.rs

//! `ulp`: the unit in the last place, always positive, exact.

use elementa::f64::ulp;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

const QUANTUM: u64 = 0x0000_0000_0000_0001; // 2^−1074

#[test]
fn zero_gives_the_subnormal_quantum() {
    assert_bits(ulp(0.0), QUANTUM);
    assert_bits(ulp(-0.0), QUANTUM);
}

#[test]
fn infinity_gives_infinity() {
    assert_bits(ulp(f64::INFINITY), f64::INFINITY.to_bits());
    assert_bits(ulp(f64::NEG_INFINITY), f64::INFINITY.to_bits());
}

#[test]
fn nan_is_canonicalized_by_ulp() {
    assert_bits(
        ulp(f64::from_bits(0xFFF8_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn the_result_is_positive_for_negative_input() {
    assert_bits(ulp(-1.0), ulp(1.0).to_bits());
}

#[test]
fn one_has_the_textbook_ulp() {
    // ulp(1) = 2^−52.
    assert_bits(ulp(1.0), 0x3CB0_0000_0000_0000);
}

#[test]
fn the_largest_finite_has_ulp_two_to_the_971() {
    assert_bits(ulp(f64::MAX), 0x7CA0_0000_0000_0000);
}

#[test]
fn subnormals_share_the_quantum() {
    assert_bits(ulp(f64::from_bits(QUANTUM)), QUANTUM);
    assert_bits(ulp(f64::from_bits(0x000F_FFFF_FFFF_FFFF)), QUANTUM);
}

#[test]
fn the_smallest_normal_binades_still_give_the_quantum() {
    // The max(e, −1022) clamp makes the first normal binade's ulp equal the
    // subnormal quantum, so the spacing is continuous across the boundary.
    assert_bits(ulp(f64::from_bits(0x0010_0000_0000_0000)), QUANTUM);
    assert_bits(ulp(f64::from_bits(0x0010_0000_0000_0001)), QUANTUM);
}

#[test]
fn the_subnormal_result_band_ends_at_exponent_field_53() {
    // Exponent field 52 still yields a subnormal power of two; field 53
    // yields the smallest normal. Both sides of that seam:
    assert_bits(ulp(f64::from_bits(52 << 52)), 0x0008_0000_0000_0000);
    assert_bits(ulp(f64::from_bits(53 << 52)), 0x0010_0000_0000_0000);
}
