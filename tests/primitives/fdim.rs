// tests/primitives/fdim.rs

//! `fdim`: the positive difference, correctly rounded.

use elementa::f64::fdim;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn fdim_nan_inputs_are_canonicalized() {
    assert_bits(
        fdim(f64::from_bits(0x7FF8_0000_0000_BEEF), 1.0),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        fdim(1.0, f64::from_bits(0xFFF0_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn fdim_not_greater_returns_positive_zero() {
    assert_bits(fdim(1.0, 2.0), 0);
    assert_bits(fdim(3.0, 3.0), 0);
    assert_bits(fdim(f64::NEG_INFINITY, 0.0), 0);
    assert_bits(fdim(f64::INFINITY, f64::INFINITY), 0);
    assert_bits(fdim(f64::NEG_INFINITY, f64::NEG_INFINITY), 0);
}

#[test]
fn fdim_zero_pairs_return_positive_zero() {
    assert_bits(fdim(0.0, -0.0), 0);
    assert_bits(fdim(-0.0, 0.0), 0);
    assert_bits(fdim(0.0, 0.0), 0);
    assert_bits(fdim(-0.0, -0.0), 0);
}

#[test]
fn fdim_infinite_differences_are_positive_infinity() {
    assert_bits(fdim(f64::INFINITY, 1.0), f64::INFINITY.to_bits());
    assert_bits(fdim(1.0, f64::NEG_INFINITY), f64::INFINITY.to_bits());
    assert_bits(
        fdim(f64::INFINITY, f64::NEG_INFINITY),
        f64::INFINITY.to_bits(),
    );
}

#[test]
fn fdim_exact_differences_pass_through() {
    assert_bits(fdim(3.0, 1.0), 2.0f64.to_bits());
    assert_bits(fdim(1.5, -0.25), 1.75f64.to_bits());
    // 1 - (1 - 2^-53) = 2^-53, exactly.
    assert_bits(
        fdim(1.0, f64::from_bits(0x3FEF_FFFF_FFFF_FFFF)),
        0x3CA0_0000_0000_0000,
    );
}

#[test]
fn fdim_overflows_to_infinity() {
    // 2 * MAX is far past the threshold.
    assert_bits(fdim(f64::MAX, -f64::MAX), f64::INFINITY.to_bits());
    // MAX + 2^970 is an exact tie between MAX (odd significand) and
    // 2^1024 (even): ties-to-even rounds up, through the carry, to +inf.
    assert_bits(
        fdim(f64::MAX, -f64::from_bits(0x7C90_0000_0000_0000)),
        f64::INFINITY.to_bits(),
    );
    // Just below that tie stays at MAX.
    assert_bits(
        fdim(f64::MAX, -f64::from_bits(0x7C8F_FFFF_FFFF_FFFF)),
        f64::MAX.to_bits(),
    );
}

#[test]
fn fdim_rounds_ties_to_even() {
    // 1 + 2^-53: the guard bit is set with nothing below, and 1 has the
    // even significand.
    assert_bits(
        fdim(1.0, -f64::from_bits(0x3CA0_0000_0000_0000)),
        1.0f64.to_bits(),
    );
    // 1 + 2^-53 + 2^-105: the sticky flag breaks the tie upward.
    assert_bits(
        fdim(1.0, -f64::from_bits(0x3CA0_0000_0000_0001)),
        0x3FF0_0000_0000_0001,
    );
}

#[test]
fn fdim_subnormal_results_are_exact() {
    // Differences of subnormals are whole multiples of 2^-1074.
    assert_bits(fdim(f64::from_bits(3), f64::from_bits(1)), 2);
    assert_bits(
        fdim(f64::from_bits(0x000F_FFFF_FFFF_FFFF), f64::from_bits(1)),
        0x000F_FFFF_FFFF_FFFE,
    );
    // A normal pair whose difference is subnormal: 2^-1022 - 2^-1074.
    assert_bits(
        fdim(f64::from_bits(0x0010_0000_0000_0000), f64::from_bits(1)),
        0x000F_FFFF_FFFF_FFFF,
    );
}
