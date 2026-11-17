// tests/algebraic/midpoint.rs

//! `midpoint`: the correctly rounded (x + y)/2, without overflow.
//!
//! Every expected value was computed in exact arithmetic during planning
//! and re-checked through the oracle; none came from the implementation.

use elementa::f64::midpoint;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn midpoint_nan_inputs_are_canonicalized() {
    assert_bits(midpoint(f64::NAN, 1.0), 0x7FF8_0000_0000_0000);
    assert_bits(midpoint(1.0, f64::NAN), 0x7FF8_0000_0000_0000);
    assert_bits(
        midpoint(f64::from_bits(0x7FF8_0000_0000_BEEF), 1.0),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        midpoint(1.0, f64::from_bits(0xFFF8_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn midpoint_opposite_infinities_are_nan() {
    assert_bits(
        midpoint(f64::INFINITY, f64::NEG_INFINITY),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        midpoint(f64::NEG_INFINITY, f64::INFINITY),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn midpoint_infinities_pass_through() {
    assert_bits(midpoint(f64::INFINITY, 1.0), f64::INFINITY.to_bits());
    assert_bits(
        midpoint(f64::NEG_INFINITY, f64::MAX),
        f64::NEG_INFINITY.to_bits(),
    );
    assert_bits(
        midpoint(f64::INFINITY, f64::INFINITY),
        f64::INFINITY.to_bits(),
    );
    assert_bits(
        midpoint(f64::NEG_INFINITY, f64::NEG_INFINITY),
        f64::NEG_INFINITY.to_bits(),
    );
}

#[test]
fn midpoint_exact_zero_signs_follow_the_sum_rule() {
    assert_bits(midpoint(0.0, -0.0), 0);
    assert_bits(midpoint(-0.0, 0.0), 0);
    assert_bits(midpoint(-0.0, -0.0), 0x8000_0000_0000_0000);
    assert_bits(midpoint(2.5, -2.5), 0);
    assert_bits(midpoint(-1.0, 1.0), 0);
    assert_bits(midpoint(1.0, -1.0), 0);
}

#[test]
fn midpoint_small_exact_values() {
    assert_bits(midpoint(1.0, 3.0), 2.0f64.to_bits());
}

#[test]
fn midpoint_normal_ties_round_to_even() {
    // (1 + 2^-53)/2 = 0.5 + 2^-54: halfway between 0.5 and 0.5 + 2^-53.
    assert_bits(
        midpoint(1.0, f64::from_bits(0x3CA0_0000_0000_0000)),
        0.5f64.to_bits(),
    );
    // (1 + 3*2^-53)/2 = 0.5 + 1.5 ulps: up to the even neighbor 0.5 + 2^-52.
    assert_bits(
        midpoint(1.0, f64::from_bits(0x3CB8_0000_0000_0000)),
        0x3FE0_0000_0000_0002,
    );
}

#[test]
fn midpoint_never_overflows() {
    assert_bits(midpoint(f64::MAX, f64::MAX), f64::MAX.to_bits());
    assert_bits(midpoint(f64::MAX, -f64::MAX), 0);
}

#[test]
fn midpoint_ties_at_the_top_of_the_range() {
    // MAX - ulp/2: halfway between MAX (odd) and its neighbor (even).
    let below = f64::from_bits(0x7FEF_FFFF_FFFF_FFFE);
    assert_bits(midpoint(f64::MAX, below), below.to_bits());
    assert_bits(midpoint(-f64::MAX, -below), (-below).to_bits());
}

#[test]
fn midpoint_subnormal_ties_round_to_even() {
    let quantum = f64::from_bits(1); // 2^-1074
    assert_bits(midpoint(quantum, 0.0), 0); // 2^-1075 ties down to +0
    assert_bits(midpoint(-quantum, 0.0), 0x8000_0000_0000_0000); // keeps the exact sign
    assert_bits(midpoint(f64::from_bits(3), 0.0), 2); // 1.5 quanta up to 2^-1073
    // 2^-1023 + 2^-1075: halfway between 2^-1023 (even) and the next value.
    assert_bits(midpoint(f64::MIN_POSITIVE, quantum), 0x0008_0000_0000_0000);
}

#[test]
fn midpoint_of_a_value_with_itself_is_that_value() {
    for x in [f64::from_bits(1), f64::MAX, -2.5, -0.0] {
        assert_bits(midpoint(x, x), x.to_bits());
    }
}
