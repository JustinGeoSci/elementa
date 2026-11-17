// tests/algebraic/fma.rs

//! `fma`: the fused multiply-add, rounded once.
//!
//! Every expected bit pattern was computed in exact arithmetic during
//! planning and re-checked through the oracle; none came from the
//! implementation.

use elementa::f64::fma;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn fma_nan_inputs_are_canonicalized() {
    assert_bits(fma(f64::NAN, 1.0, 1.0), 0x7FF8_0000_0000_0000);
    assert_bits(fma(1.0, f64::NAN, 1.0), 0x7FF8_0000_0000_0000);
    assert_bits(
        fma(1.0, 1.0, f64::from_bits(0x7FF8_0000_0000_BEEF)),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        fma(1.0, 1.0, f64::from_bits(0xFFF8_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn fma_invalid_products_are_nan() {
    assert_bits(fma(f64::INFINITY, 0.0, 1.0), 0x7FF8_0000_0000_0000);
    assert_bits(fma(-0.0, f64::INFINITY, 1.0), 0x7FF8_0000_0000_0000);
    // C requires a NaN here too, so the NaN-first ordering is safe.
    assert_bits(fma(f64::INFINITY, 0.0, f64::NAN), 0x7FF8_0000_0000_0000);
}

#[test]
fn fma_opposite_infinities_are_nan() {
    assert_bits(
        fma(f64::INFINITY, 1.0, f64::NEG_INFINITY),
        0x7FF8_0000_0000_0000,
    );
    // The product is +inf, so -inf in z still annihilates.
    assert_bits(
        fma(f64::NEG_INFINITY, -1.0, f64::NEG_INFINITY),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn fma_infinite_products_carry_the_xor_sign() {
    assert_bits(fma(f64::INFINITY, -1.0, 0.0), f64::NEG_INFINITY.to_bits());
    assert_bits(
        fma(f64::INFINITY, 1.0, f64::INFINITY),
        f64::INFINITY.to_bits(),
    );
}

#[test]
fn fma_infinite_z_passes_through() {
    assert_bits(
        fma(1.0, 1.0, f64::NEG_INFINITY),
        f64::NEG_INFINITY.to_bits(),
    );
    assert_bits(fma(-5.0, 2.0, f64::INFINITY), f64::INFINITY.to_bits());
    // z's infinity must win even against a finite product that would
    // overflow the other way on its own.
    assert_bits(
        fma(f64::MAX, f64::MAX, f64::NEG_INFINITY),
        f64::NEG_INFINITY.to_bits(),
    );
}

#[test]
fn fma_exact_zero_signs_follow_the_sum_rule() {
    assert_bits(fma(0.0, 1.0, 0.0), 0);
    assert_bits(fma(-0.0, 1.0, 0.0), 0);
    assert_bits(fma(0.0, 1.0, -0.0), 0);
    assert_bits(fma(-0.0, 1.0, -0.0), 0x8000_0000_0000_0000);
    // The product -0 * -1 is +0, so both-negative no longer holds.
    assert_bits(fma(-0.0, -1.0, -0.0), 0);
    // Cancellations of nonzero addends are +0, never z's or the
    // product's sign.
    assert_bits(fma(2.0, 3.0, -6.0), 0);
    assert_bits(fma(-2.0, 3.0, 6.0), 0);
}

#[test]
fn fma_zero_product_returns_z_exactly() {
    assert_bits(fma(0.0, 5.0, 3.0), 3.0f64.to_bits());
    assert_bits(fma(-0.0, 5.0, 3.0), 3.0f64.to_bits());
    assert_bits(
        fma(0.0, 5.0, f64::from_bits(0x8000_0000_0000_0001)),
        0x8000_0000_0000_0001,
    );
    assert_bits(
        fma(-0.0, 5.0, f64::from_bits(0x8000_0000_0000_0001)),
        0x8000_0000_0000_0001,
    );
}

#[test]
fn fma_small_exact_values() {
    assert_bits(fma(2.0, 3.0, 1.0), 7.0f64.to_bits());
    assert_bits(fma(2.0, 3.0, -1.0), 5.0f64.to_bits());
}

#[test]
fn fma_recovers_the_product_rounding_error() {
    // x = 1 + 2^-27: x^2 = 1 + 2^-26 + 2^-54, and RN(x^2) = 1 + 2^-26,
    // so the fused subtraction recovers the error term 2^-54 exactly.
    let x = f64::from_bits(0x3FF0_0000_0200_0000);
    let rn = f64::from_bits(0x3FF0_0000_0400_0000);
    assert_bits(fma(x, x, -rn), 0x3C90_0000_0000_0000);
}

#[test]
fn fma_product_tie_rounds_to_even() {
    // (2^52 + 1) * 3 = 2^53 + 2^52 + 3, an odd value in [2^53, 2^54):
    // an exact midpoint, congruent to 3 mod 4, so it rounds up to even.
    assert_bits(
        fma(4_503_599_627_370_497.0, 3.0, 0.0),
        13_510_798_882_111_492.0f64.to_bits(),
    );
}

#[test]
fn fma_ties_against_z_round_to_even() {
    let half_ulp = f64::from_bits(0x3CA0_0000_0000_0000); // 2^-53
    assert_bits(fma(half_ulp, 1.0, 1.0), 1.0f64.to_bits()); // down to even
    assert_bits(
        fma(half_ulp, 1.0, f64::from_bits(0x3FF0_0000_0000_0001)),
        0x3FF0_0000_0000_0002, // up to even
    );
}

#[test]
fn fma_lower_binade_ties_use_the_halved_gap() {
    // Below 1 the ulp halves: 1 - 2^-54 is the midpoint between 1 and
    // 1 - 2^-53, and ties to even land back on 1.
    assert_bits(
        fma(-f64::from_bits(0x3C90_0000_0000_0000), 1.0, 1.0),
        1.0f64.to_bits(),
    );
    // One full lower-binade ulp down is exact, not a tie.
    assert_bits(
        fma(-f64::from_bits(0x3CA0_0000_0000_0000), 1.0, 1.0),
        0x3FEF_FFFF_FFFF_FFFF,
    );
}

#[test]
fn fma_near_tie_is_decided_by_sticky() {
    // 2^-53 * (1 + 2^-52) exceeds the midpoint by 2^-105: only the
    // sticky flag can push the result up.
    assert_bits(
        fma(
            f64::from_bits(0x3CA0_0000_0000_0000),
            f64::from_bits(0x3FF0_0000_0000_0001),
            1.0,
        ),
        0x3FF0_0000_0000_0001,
    );
}

#[test]
fn fma_has_no_intermediate_overflow() {
    // The product 2*MAX exceeds MAX, but nothing is rounded before the
    // sum, so the exact result is representable.
    assert_bits(fma(f64::MAX, 2.0, -f64::MAX), f64::MAX.to_bits());
}

#[test]
fn fma_overflow_threshold_is_exact() {
    // MAX + 2^970 is exactly the midpoint between MAX and 2^1024: IEEE's
    // threshold, rounding to +inf; one binade lower stays at MAX.
    assert_bits(
        fma(f64::MAX, 1.0, f64::from_bits(0x7C90_0000_0000_0000)),
        f64::INFINITY.to_bits(),
    );
    assert_bits(
        fma(f64::MAX, 1.0, f64::from_bits(0x7C80_0000_0000_0000)),
        f64::MAX.to_bits(),
    );
}

#[test]
fn fma_subnormal_results_round_once() {
    let quantum = f64::from_bits(1); // 2^-1074
    assert_bits(fma(quantum, 0.5, 0.0), 0); // an exact tie, to even: +0
    assert_bits(fma(-quantum, 0.5, 0.0), 0x8000_0000_0000_0000); // the exact value's sign
    assert_bits(fma(quantum, 0.75, 0.0), 1); // three quarter-quanta round up
    assert_bits(fma(quantum, quantum, quantum), 1); // the square only sets sticky
}

#[test]
fn fma_is_commutative_bit_for_bit() {
    let (x, y, z) = (
        f64::from_bits(0x3FF0_0000_0200_0000),
        f64::from_bits(0x4008_0000_0000_0003),
        f64::from_bits(0xBCA0_0000_0000_0001),
    );
    assert_eq!(fma(x, y, z).to_bits(), fma(y, x, z).to_bits());
}
