// tests/algebraic/fma.rs

//! `fma`: the fused multiply-add, rounded once.
//!
//! Every expected bit pattern was computed independently in exact
//! arithmetic; none came from the implementation.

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

// ===========================================================================
// The fast path: Boldo and Melquiond's emulation by rounding to odd
// ===========================================================================
//
// Inside its window `fma` emulates the fused operation with error-free
// transformations and one sum rounded to odd; outside it the exact path
// runs. Every expected value below was computed by the exact path and
// re-checked independently in exact rational arithmetic.

/// 2^k as a double, for -1022 <= k <= 1023.
fn pow2(k: i32) -> f64 {
    f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
}

#[test]
fn fma_rounding_to_odd_counterexample() {
    // Boldo and Melquiond (2008, p. 465): a·b = 1 - 2^-54 exactly, the
    // midpoint below 1, so the result depends only on the sign of a tiny c.
    // Rounding the neglected terms to nearest instead of to odd would give
    // 1 for both signs.
    let a = 1.0 + pow2(-27);
    let b = 1.0 - pow2(-27);
    let tiny = pow2(-150);
    assert_bits(fma(a, b, tiny), 1.0_f64.to_bits());
    assert_bits(fma(a, b, -tiny), 0x3FEF_FFFF_FFFF_FFFF); // 1 - 2^-53
    assert_bits(fma(-a, b, -tiny), (-1.0_f64).to_bits());
    assert_bits(fma(-a, b, tiny), 0xBFEF_FFFF_FFFF_FFFF);
    // With c = 0 the product rounds to nearest on its own: the tie goes to 1.
    assert_bits(fma(a, b, 0.0), 1.0_f64.to_bits());
}

#[test]
fn fma_window_edges() {
    let cases: [(u64, u64, u64, u64); 6] = [
        // Ex + Ey = -968, the window's lower edge: the exact error term.
        (
            0x21B8_0000_0000_0002,
            0x21B4_0000_0000_0004,
            0x837E_0000_0000_0009,
            0x801F_FFFF_FFFF_FFE0,
        ),
        // Ex + Ey = 1021, the upper edge.
        (
            0x5FDC_0000_0000_0002,
            0x5FE8_0000_0000_0004,
            0xFFB0_0000_0000_0000,
            0x7FD1_0000_0000_0005,
        ),
        // Ex + Ey = 1022, just outside.
        (
            0x5FEC_0000_0000_0000,
            0x5FE8_0000_0000_0000,
            0xFFB0_0000_0000_0000,
            0x7FE3_0000_0000_0000,
        ),
        // A factor in the top admitted binade (field 2018).
        (
            0x7E1F_FFFF_FFFF_FFFF,
            0x3FF4_CCCC_CCCC_CCCD,
            0x7E70_0000_0000_0000,
            0x7E70_A666_6666_6666,
        ),
        // z in the top admitted binade (field 2044), and just above it.
        (
            0x3FF8_0000_0000_0002,
            0x3FF8_0000_0000_0003,
            0xFFBF_FFFF_FFFF_FFFF,
            0xFFBF_FFFF_FFFF_FFFF,
        ),
        (
            0x3FF8_0000_0000_0002,
            0x3FF8_0000_0000_0003,
            0xFFCF_FFFF_FFFF_FFFF,
            0xFFCF_FFFF_FFFF_FFFF,
        ),
    ];
    for (x, y, z, want) in cases {
        let (x, y, z) = (f64::from_bits(x), f64::from_bits(y), f64::from_bits(z));
        assert_bits(fma(x, y, z), want);
        assert_bits(fma(y, x, z), want);
    }
}

#[test]
fn fma_outside_the_window_where_emulation_would_fail() {
    // Products below the window, where Dekker's error term is no longer
    // representable, and a factor above it, where the split overflows: the
    // emulation would return a wrong result here, the exact path doesn't.
    let cases: [(u64, u64, u64, u64); 4] = [
        (
            0x27AE_20F7_C224_F3CC,
            0x19C3_2E96_54E2_CDAE,
            0x8182_0F70_09E2_78C7,
            0x0000_0000_001F_540F,
        ),
        (
            0x300C_73A9_9EE5_2F06,
            0x1023_6ED7_E760_66BA,
            0x8041_473A_443E_9217,
            0x8000_0000_0000_0000,
        ),
        (
            0x319F_2B41_85BC_31A9,
            0x0D59_A8FA_7F46_A3C1,
            0x8000_000C_7F31_2331,
            0x8000_0000_0000_0000,
        ),
        (
            0x7E44_9FEE_408F_7F41,
            0x3F66_61FE_C45E_FD0A,
            0xF833_DA20_6C67_0528,
            0x7DBC_DA39_9534_8E2F,
        ),
    ];
    for (x, y, z, want) in cases {
        assert_bits(
            fma(f64::from_bits(x), f64::from_bits(y), f64::from_bits(z)),
            want,
        );
    }
}

#[test]
fn fma_results_past_the_top_overflow_exactly() {
    assert_bits(
        fma(1.5 * pow2(1022), 2.0, 1.5 * pow2(1022)),
        f64::INFINITY.to_bits(),
    );
    assert_bits(
        fma(-1.5 * pow2(1022), 2.0, -1.5 * pow2(1022)),
        f64::NEG_INFINITY.to_bits(),
    );
    assert_bits(fma(f64::MAX, 1.0, f64::MAX), f64::INFINITY.to_bits());
}

#[test]
fn fma_zero_shortcuts_keep_every_sign() {
    let zeros = [0.0_f64, -0.0];
    let finite = [0.0_f64, -0.0, 1.5, -2.25, f64::from_bits(1), -f64::MAX];
    // A zero factor: the product is an exact signed zero and one IEEE
    // addition gives the fused result, including the sign rule for zeros.
    for x in zeros {
        for y in finite {
            for z in finite {
                assert_bits(fma(x, y, z), (x * y + z).to_bits());
                assert_bits(fma(y, x, z), (y * x + z).to_bits());
            }
        }
    }
    // z = ±0 with a nonzero product: the product's own rounding, its
    // overflow, and the sign of an underflow to zero.
    for z in zeros {
        assert_bits(fma(pow2(-600), pow2(-600), z), 0);
        assert_bits(fma(-pow2(-600), pow2(-600), z), 0x8000_0000_0000_0000);
        assert_bits(fma(pow2(600), pow2(600), z), f64::INFINITY.to_bits());
        assert_bits(fma(1.5, 1.5, z), 2.25_f64.to_bits());
    }
}

#[test]
fn fma_exact_cancellation_is_positive_zero() {
    // An exact product cancelled by z: +0 under round to nearest.
    for (x, y) in [(1.5, 2.0), (-3.0, 0.25), (pow2(500), pow2(-700))] {
        assert_bits(fma(x, y, -(x * y)), 0);
        assert_bits(fma(-x, y, x * y), 0);
    }
    // Outside the emulation's window (a subnormal factor) the exact path
    // decides the cancellation, with the same +0.
    let t = f64::from_bits(1); // 2^-1074
    assert_bits(fma(t, 3.0, -3.0 * t), 0);
    assert_bits(fma(-t, 3.0, 3.0 * t), 0);
    assert_bits(fma(t, -pow2(40), f64::from_bits(1 << 40)), 0);
    // An inexact product: z = -RN(x·y) leaves the exact error term.
    let x = 1.0 + pow2(-52);
    assert_bits(fma(x, x, -(1.0 + pow2(-51))), pow2(-104).to_bits());
}
