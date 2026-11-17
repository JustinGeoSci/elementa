// tests/algebraic/cbrt.rs

//! `cbrt`: the correctly rounded real cube root.
//!
//! The expected bit patterns for irrational results were computed in
//! exact integer arithmetic during planning and re-checked through the
//! oracle in this step; none came from the implementation.

use elementa::f64::cbrt;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn cbrt_nan_inputs_are_canonicalized() {
    assert_bits(cbrt(f64::NAN), 0x7FF8_0000_0000_0000);
    assert_bits(
        cbrt(f64::from_bits(0x7FF8_0000_0000_BEEF)),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        cbrt(f64::from_bits(0xFFF0_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
}

#[test]
fn cbrt_zeros_keep_their_sign() {
    assert_bits(cbrt(0.0), 0);
    assert_bits(cbrt(-0.0), 0x8000_0000_0000_0000);
}

#[test]
fn cbrt_infinities_keep_their_sign() {
    assert_bits(cbrt(f64::INFINITY), f64::INFINITY.to_bits());
    assert_bits(cbrt(f64::NEG_INFINITY), f64::NEG_INFINITY.to_bits());
}

#[test]
fn cbrt_exact_cubes_pass_through() {
    assert_bits(cbrt(1.0), 1.0f64.to_bits());
    assert_bits(cbrt(8.0), 2.0f64.to_bits());
    assert_bits(cbrt(27.0), 3.0f64.to_bits());
    assert_bits(cbrt(-0.125), (-0.5f64).to_bits());
}

#[test]
fn cbrt_of_two_needs_the_sticky_flag() {
    // ∛2's guard bit is set and the kept significand is even, so a
    // dropped sticky flag would let ties-to-even round down.
    assert_bits(cbrt(2.0), 0x3FF4_28A2_F98D_728B);
}

#[test]
fn cbrt_is_odd_bit_for_bit() {
    assert_bits(cbrt(-2.0), 0xBFF4_28A2_F98D_728B);
    assert_bits(cbrt(-27.0), (-3.0f64).to_bits());
}

#[test]
fn cbrt_carries_across_the_binade_boundary() {
    // 2^54 - 2: the search lands on q = 2^54 - 1 and the rounding
    // carries up to the next power of two, 2^18.
    assert_bits(cbrt(18_014_398_509_481_982.0), 262_144.0f64.to_bits());
}

#[test]
fn cbrt_subnormal_inputs_are_correct() {
    // ∛(2^-1074) = 2^-358 exactly.
    assert_bits(cbrt(f64::from_bits(1)), 0x2990_0000_0000_0000);
    // ∛(27·2^-1074) = 3·2^-358, exact.
    assert_bits(cbrt(f64::from_bits(27)), 0x29A8_0000_0000_0000);
    // 2^-1072: a subnormal whose normalized form sits one shift away from
    // the boundary cases above, pinning the normalization shift exactly.
    assert_bits(cbrt(f64::from_bits(4)), 0x2999_65FE_A53D_6E3D);
}

#[test]
fn cbrt_covers_every_negative_exponent_residue() {
    // The three exponent residues below 1, so the biased residue
    // computation is exercised where a signed remainder would go wrong:
    // e ≡ 1 (mod 3) at 0.5 (s = 109), e ≡ 2 at -0.125 (s = 107, under
    // exact_cubes), and e ≡ 0 at 2 (s = 108, under cbrt_of_two).
    assert_bits(cbrt(0.5), 0x3FE9_65FE_A53D_6E3D);
    assert_bits(cbrt(0.25), 0x3FE4_28A2_F98D_728B);
}

#[test]
fn cbrt_at_the_ends_of_the_range() {
    assert_bits(cbrt(f64::MAX), 0x5544_28A2_F98D_728B);
    assert_bits(cbrt(f64::MIN_POSITIVE), 0x2AA4_28A2_F98D_728B);
}

#[test]
fn cbrt_near_midpoint_straddle_rounds_both_ways() {
    // From m = 2^53 + 1: ⌊m³/2^109⌋ and its successor are doubles whose
    // cube roots sit just below and just above the midpoint m, so the
    // pair must round down to 2^53 and up to 2^53 + 2.
    assert_bits(
        cbrt(f64::from_bits(0x49E0_0000_0000_0001)),
        9_007_199_254_740_992.0f64.to_bits(),
    );
    assert_bits(
        cbrt(f64::from_bits(0x49E0_0000_0000_0002)),
        9_007_199_254_740_994.0f64.to_bits(),
    );
}
