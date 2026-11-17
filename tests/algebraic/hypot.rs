// tests/algebraic/hypot.rs

//! `hypot`: the correctly rounded Euclidean distance.
//!
//! The tie cases rest on Pythagorean triples with an odd hypotenuse in
//! [2^53, 2^54), where doubles are spaced 2 apart, so the exact result is
//! a midpoint. A primitive triple's hypotenuse is 1 (mod 4) and ties
//! down; a triple scaled by 3 with the hypotenuse still odd in that
//! binade is 3 (mod 4) and ties up. Both constants below were verified
//! by exact integer arithmetic (X² + Y² = Z² with Z odd in the binade),
//! and the oracle suite re-verifies the direction of every tie.

use elementa::f64::hypot;

#[track_caller]
fn assert_bits(result: f64, expected: u64) {
    let got = result.to_bits();
    assert!(
        got == expected,
        "got 0x{got:016x}, expected 0x{expected:016x}"
    );
}

#[test]
fn hypot_infinity_beats_nan() {
    // IEEE 754-2019 9.2.1: hypot(±∞, qNaN) is +∞, in either position.
    assert_bits(hypot(f64::INFINITY, f64::NAN), f64::INFINITY.to_bits());
    assert_bits(hypot(f64::NAN, f64::NEG_INFINITY), f64::INFINITY.to_bits());
    assert_bits(
        hypot(f64::from_bits(0x7FF0_0000_0000_0001), f64::NEG_INFINITY),
        f64::INFINITY.to_bits(),
    );
}

#[test]
fn hypot_infinite_operands_are_positive_infinity() {
    assert_bits(hypot(f64::NEG_INFINITY, 1.0), f64::INFINITY.to_bits());
    assert_bits(hypot(0.0, f64::INFINITY), f64::INFINITY.to_bits());
    assert_bits(
        hypot(f64::NEG_INFINITY, f64::INFINITY),
        f64::INFINITY.to_bits(),
    );
}

#[test]
fn hypot_nan_inputs_are_canonicalized() {
    assert_bits(
        hypot(f64::from_bits(0x7FF8_0000_0000_BEEF), 1.0),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(
        hypot(1.0, f64::from_bits(0xFFF0_0000_0000_0001)),
        0x7FF8_0000_0000_0000,
    );
    assert_bits(hypot(f64::NAN, f64::NAN), 0x7FF8_0000_0000_0000);
}

#[test]
fn hypot_with_a_zero_is_the_absolute_value() {
    assert_bits(hypot(-5.0, 0.0), 5.0f64.to_bits());
    assert_bits(hypot(0.0, -3.0), 3.0f64.to_bits());
    assert_bits(
        hypot(f64::from_bits(0x0000_0000_0000_0001), -0.0),
        0x0000_0000_0000_0001,
    );
    assert_bits(hypot(-0.0, f64::MAX), f64::MAX.to_bits());
}

#[test]
fn hypot_of_zeros_is_positive_zero() {
    assert_bits(hypot(0.0, 0.0), 0);
    assert_bits(hypot(-0.0, 0.0), 0);
    assert_bits(hypot(-0.0, -0.0), 0);
}

#[test]
fn hypot_exact_triples_pass_through() {
    assert_bits(hypot(3.0, 4.0), 5.0f64.to_bits());
    assert_bits(hypot(-4.0, 3.0), 5.0f64.to_bits());
    // The same triple in 2^-1074 units: subnormal in, subnormal out, exact.
    assert_bits(hypot(f64::from_bits(3), f64::from_bits(4)), 5);
}

#[test]
fn hypot_primitive_triple_tie_rounds_down() {
    // X = 2^53 + 2^27, Y = 2^27 + 1: X² + Y² = Z² with Z = 2^53 + 2^27 + 1,
    // odd in [2^53, 2^54), so the result is an exact midpoint. Z ≡ 1 (mod 4),
    // so the even neighbor is Z - 1 = X itself.
    assert_bits(
        hypot(9_007_199_388_958_720.0, 134_217_729.0),
        9_007_199_388_958_720.0_f64.to_bits(),
    );
}

#[test]
fn hypot_scaled_triple_tie_rounds_up() {
    // Three times the primitive triple from m = 38745322, n = 38745321:
    // cX = 9007199628830172 and cY = 232471929 are exact doubles, and
    // cZ = 9007199628830175 ≡ 3 (mod 4) is odd in [2^53, 2^54), so this
    // midpoint's even neighbor is cZ + 1, above it.
    assert_bits(
        hypot(9_007_199_628_830_172.0, 232_471_929.0),
        0x4340_0000_0B26_12F0,
    );
}

#[test]
fn hypot_near_tie_rounds_up() {
    // The primitive tie's Y, one unit larger: the sum exceeds the midpoint
    // Z² by 2Y + 1, so the sticky flag must push the result up to Z + 1.
    assert_bits(
        hypot(9_007_199_388_958_720.0, 134_217_730.0),
        0x4340_0000_0400_0001,
    );
}

#[test]
fn hypot_overflows_to_infinity() {
    assert_bits(hypot(f64::MAX, f64::MAX), f64::INFINITY.to_bits());
    // The largest y for which hypot(MAX, y) still rounds inside: the exact
    // sum stays below (2^1024 - 2^970)², the midpoint above MAX.
    assert_bits(
        hypot(f64::MAX, f64::from_bits(0x7E46_A09E_667F_3BCC)),
        f64::MAX.to_bits(),
    );
}

#[test]
fn hypot_subnormal_results_are_correct() {
    // 5 and 12 in 2^-1074 units: hypot is exactly 13 units, still subnormal.
    assert_bits(hypot(f64::from_bits(5), f64::from_bits(12)), 13);
    // Irrational subnormal: hypot(1, 1) units is √2 units, rounds to 1.
    assert_bits(hypot(f64::from_bits(1), f64::from_bits(1)), 1);
}

#[test]
fn hypot_tiny_term_only_sets_sticky() {
    // 2^-60 squared sits far below 1's last bit: the result stays exactly 1,
    // and the sticky flag alone must absorb the tail.
    assert_bits(
        hypot(1.0, f64::from_bits(0x3C30_0000_0000_0000)),
        1.0f64.to_bits(),
    );
    assert_bits(
        hypot(f64::from_bits(0x3C30_0000_0000_0000), -1.0),
        1.0f64.to_bits(),
    );
}

#[test]
fn hypot_window_sticky_decides_the_guard() {
    // Constructed so the extraction's 112-bit window is a perfect square
    // whose root q = 4u (u odd) sits exactly on a rounding midpoint, while
    // nonzero bits of y² fall entirely below the window: with
    // x = 5348024557502844·2^26 and y = 4907683914469031,
    // ⌊(x² + y²)/4^46⌋ = (4u)² for u = 10696049115005689 ≡ 1 (mod 8), and
    // (x² + y²) mod 4^23 ≠ 0. The true root is strictly above the midpoint
    // u·2^25, so the result must be the upper neighbor; only the window's
    // sticky flag carries that, since the isqrt remainder is zero. The
    // constants were verified by exact integer arithmetic.
    assert_bits(
        hypot(
            f64::from_bits(0x44D3_0000_0000_017C),
            f64::from_bits(0x4331_6F83_3464_4EA7),
        ),
        0x44D3_0000_0000_017D,
    );
}
