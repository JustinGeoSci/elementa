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

// ===========================================================================
// The two-argument fast path, checked against the exact engine
// ===========================================================================
//
// `hypot` decides most inputs by a fast estimate and an exact midpoint
// comparison; `hypotn` always runs the exact engine. Both are correctly
// rounded, so they must agree bit for bit. These tests aim at the fast
// path's seams.

use elementa::f64::hypotn;

#[track_caller]
fn same_as_engine(x: f64, y: f64) {
    let (fast, exact) = (hypot(x, y).to_bits(), hypotn(&[x, y]).to_bits());
    assert!(
        fast == exact,
        "hypot(0x{:016x}, 0x{:016x}) = 0x{fast:016x}, exact engine 0x{exact:016x}",
        x.to_bits(),
        y.to_bits()
    );
}

/// 2^k as a double, for -1022 <= k <= 1023.
fn pow2(k: i32) -> f64 {
    f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
}

/// The 32 doubles on each side of x (and x itself).
fn around(x: f64) -> impl Iterator<Item = f64> {
    let b = x.to_bits();
    (b - 32..=b + 32).map(f64::from_bits)
}

#[test]
fn hypot_fast_early_return_seam() {
    // b = 2^(k - 60) is the first b the fast path computes; below it the
    // result is a. Around b = 2^(k - 26) the result stops being a, which
    // checks that the early return keeps its margin.
    for k in [-950, -100, 0, 1, 500, 1023] {
        for a in [
            pow2(k),
            1.5 * pow2(k),
            f64::from_bits(pow2(k + 1).to_bits() - 1),
        ] {
            for gap in [60, 26, 27] {
                for b in around(pow2(k - gap)) {
                    same_as_engine(a, b);
                    same_as_engine(-b, a);
                }
            }
        }
    }
}

#[test]
fn hypot_fast_power_of_two_results() {
    // Results just below a power of two, where the gap below is half the
    // gap above: x just below 1 or 2 and a small y lift the root to it.
    for x in [
        f64::from_bits(0x3FEF_FFFF_FFFF_FFFF), // 1 - 2^-53
        f64::from_bits(0x3FFF_FFFF_FFFF_FFFF), // 2 - 2^-52
        f64::from_bits(0x3FEF_FFFF_FFFF_FFF0),
        pow2(1),
    ] {
        for y in [
            pow2(-26),
            pow2(-27),
            1.5 * pow2(-27),
            pow2(-26) * core::f64::consts::SQRT_2,
        ] {
            for yy in around(y) {
                same_as_engine(x, yy);
            }
        }
    }
}

#[test]
fn hypot_fast_top_binade_and_overflow() {
    // k = 1023: the scale 2^-1023 is applied in two normal steps, and the
    // result overflows exactly when the root reaches 2^1024 (IEEE's
    // threshold).
    assert_bits(hypot(f64::MAX, f64::MAX), f64::INFINITY.to_bits());
    let near = f64::from_bits(0x7FE6_A09E_667F_3BCC); // about 2^1023·sqrt(2)
    for x in around(near) {
        for y in around(near) {
            same_as_engine(x, y);
        }
    }
    for y in [1.0, pow2(960), pow2(1000), f64::MAX / 3.0] {
        same_as_engine(f64::MAX, y);
        same_as_engine(pow2(1023), y);
    }
}

#[test]
fn hypot_fast_guard_edge() {
    // Below a = 2^-960 the exact engine runs; at and above it, the fast
    // path. Both sides of the edge, with a range of second arguments.
    for a in around(pow2(-960)) {
        for scale in [1.0, 0.75, 0.5, pow2(-30), pow2(-59)] {
            same_as_engine(a, a * scale);
        }
    }
    // Further below the edge, where the fast path's scaling would no longer
    // be valid: the exact engine must run.
    for a in [pow2(-970), 1.5 * pow2(-1000), pow2(-1019), pow2(-1022)] {
        for scale in [1.0, 0.75, pow2(-20), pow2(-40)] {
            same_as_engine(a, a * scale);
        }
    }
}

#[test]
fn hypot_fast_pythagorean_ties_at_every_scale() {
    // A primitive triple ties down to the even Z - 1; a triple scaled by 3,
    // with the hypotenuse still odd in [2^53, 2^54) and 3 (mod 4), ties up
    // to Z + 1. Scaling the arguments by a power of two scales the result
    // exactly.
    let triples: [(u64, u64, u64); 2] = [
        (9_007_199_388_958_720, 134_217_729, 9_007_199_388_958_721), // down
        (9_007_199_628_830_172, 232_471_929, 9_007_199_628_830_175), // up: 3 (mod 4)
    ];
    for (x, y, z) in triples {
        #[allow(clippy::cast_precision_loss, reason = "x and y are exact doubles")]
        let (xf, yf) = (x as f64, y as f64);
        for k in [-900, -300, 0, 300, 900] {
            let s = pow2(k);
            same_as_engine(xf * s, yf * s);
            same_as_engine(yf * s, -(xf * s));
        }
        let even = if z % 4 == 1 { z - 1 } else { z + 1 };
        #[allow(
            clippy::cast_precision_loss,
            reason = "the tie's even neighbor is a double"
        )]
        let want = even as f64;
        assert_bits(hypot(xf, yf), want.to_bits());
    }
}

#[test]
fn hypot_fast_estimates_that_need_a_step() {
    // Inputs on which the estimate needed one correction step (found by
    // the library's step-count self-check). No input needing two steps
    // turned up in that search, though the proof allows two.
    let cases: [(u64, u64); 4] = [
        (0x433A_5102_3C02_55B3, 0x4339_02E4_087C_1EBC),
        (0x433A_7E19_99F3_E8EC, 0x4338_6F45_FCBB_FB6D),
        (0x4347_081E_E8F1_3CAA, 0x430E_AF57_1327_E5D8),
        (0x433A_25E2_7A47_E707, 0x4338_7D0E_4DDD_F2F0),
    ];
    for (x, y) in cases {
        same_as_engine(f64::from_bits(x), f64::from_bits(y));
        same_as_engine(f64::from_bits(y), -f64::from_bits(x));
    }
}

#[test]
#[allow(clippy::too_many_lines, reason = "the 120 constructed pairs")]
fn hypot_fast_roots_just_below_a_power_of_two() {
    // x = 2 - k·2^-52 and the largest y with x² + y² below the square of
    // 2 - 2^-53, the midpoint under 2, where the gap below 2 is half the
    // gap above it: the correctly rounded result is 2 - 2^-52, and the
    // root lies within about 2^-106 relative of the midpoint, so an
    // estimate of 2 must be moved down by the half-width midpoint test.
    // Constructed in exact rational arithmetic; scaled by powers of two.
    let cases: [(u64, u64); 120] = [
        (0x3FFF_FFFF_FFFF_FFFF, 0x3E56_A09E_667F_3BCC),
        (0x3FFF_FFFF_FFFF_FFFE, 0x3E63_988E_1409_212E),
        (0x3FFF_FFFF_FFFF_FFFD, 0x3E69_4C58_3ADA_5B51),
        (0x3FFF_FFFF_FFFF_FFFC, 0x3E6D_EEEA_1168_3F48),
        (0x3FFF_FFFF_FFFF_FFFB, 0x3E70_F876_CCDF_6CD8),
        (0x3FFF_FFFF_FFFF_FFFA, 0x3E72_C2FC_5954_56A5),
        (0x3FFF_FFFF_FFFF_FFF9, 0x3E74_6565_5F12_2FF5),
        (0x3FFF_FFFF_FFFF_FFF8, 0x3E75_E8AD_D236_A58D),
        (0x3FFF_FFFF_FFFF_FFF7, 0x3E77_52E5_0DB3_A39F),
        (0x3FFF_FFFF_FFFF_FFF6, 0x3E78_A85C_24F7_0657),
        (0x3FFF_FFFF_FFFF_FFF5, 0x3E79_EC47_4A26_1261),
        (0x3FFF_FFFF_FFFF_FFF4, 0x3E7B_211B_1C70_D020),
        (0x3FFF_FFFF_FFFF_FFF3, 0x3E7C_48C6_001F_0ABC),
        (0x3FFF_FFFF_FFFF_FFF2, 0x3E7D_64D5_1E0D_B1C2),
        (0x3FFF_FFFF_FFFF_FFF1, 0x3E7E_768D_399D_C46B),
        (0x3FFF_FFFF_FFFF_FFF0, 0x3E7F_7EFB_EB8D_4F0D),
        (0x3FFF_FFFF_FFFF_FFEF, 0x3E80_3F81_F636_B809),
        (0x3FFF_FFFF_FFFF_FFEE, 0x3E80_BBB3_07AC_AFD8),
        (0x3FFF_FFFF_FFFF_FFED, 0x3E81_3463_FA37_014B),
        (0x3FFF_FFFF_FFFF_FFEC, 0x3E81_A9DC_8F6D_F100),
        (0x3FFF_FFFF_FFFF_FFEB, 0x3E82_1C5B_70D9_F820),
        (0x3FFF_FFFF_FFFF_FFEA, 0x3E82_8C17_B933_7830),
        (0x3FFF_FFFF_FFFF_FFE9, 0x3E82_F942_2C23_C47A),
        (0x3FFF_FFFF_FFFF_FFE8, 0x3E83_6406_3044_5301),
        (0x3FFF_FFFF_FFFF_FFE7, 0x3E83_CC8A_99AF_544F),
        (0x3FFF_FFFF_FFFF_FFE6, 0x3E84_32F2_4FB0_1C76),
        (0x3FFF_FFFF_FFFF_FFE5, 0x3E84_975C_D576_8083),
        (0x3FFF_FFFF_FFFF_FFE4, 0x3E84_F9E6_BBC4_ECAE),
        (0x3FFF_FFFF_FFFF_FFE3, 0x3E85_5AAA_002A_9D55),
        (0x3FFF_FFFF_FFFF_FFE2, 0x3E85_B9BE_5D52_A9D4),
        (0x3FFF_FFFF_FFFF_FFE1, 0x3E86_1739_8F2A_AA42),
        (0x3FFF_FFFF_FFFF_FFE0, 0x3E86_732F_8D0E_2F71),
        (0x3FFF_FFFF_FFFF_FFDF, 0x3E86_CDB2_BBB2_12E5),
        (0x3FFF_FFFF_FFFF_FFDE, 0x3E87_26D4_1832_A0B7),
        (0x3FFF_FFFF_FFFF_FFDD, 0x3E87_7EA3_5D63_2E3C),
        (0x3FFF_FFFF_FFFF_FFDC, 0x3E87_D52F_2448_09E2),
        (0x3FFF_FFFF_FFFF_FFDB, 0x3E88_2A85_0079_4E64),
        (0x3FFF_FFFF_FFFF_FFDA, 0x3E88_7EB1_990B_6972),
        (0x3FFF_FFFF_FFFF_FFD9, 0x3E88_D1C0_BE7F_20A4),
        (0x3FFF_FFFF_FFFF_FFD8, 0x3E89_23BD_7E25_1644),
        (0x3FFF_FFFF_FFFF_FFD7, 0x3E89_74B2_334F_233D),
        (0x3FFF_FFFF_FFFF_FFD6, 0x3E89_C4A8_969B_706E),
        (0x3FFF_FFFF_FFFF_FFD5, 0x3E8A_13A9_CB99_6647),
        (0x3FFF_FFFF_FFFF_FFD4, 0x3E8A_61BE_6CFE_C98D),
        (0x3FFF_FFFF_FFFF_FFD3, 0x3E8A_AEEE_979B_482E),
        (0x3FFF_FFFF_FFFF_FFD2, 0x3E8A_FB41_F432_0024),
        (0x3FFF_FFFF_FFFF_FFD1, 0x3E8B_46BF_C05A_EB7F),
        (0x3FFF_FFFF_FFFF_FFD0, 0x3E8B_916E_D689_64E1),
        (0x3FFF_FFFF_FFFF_FFCF, 0x3E8B_DB55_B550_FDB1),
        (0x3FFF_FFFF_FFFF_FFCE, 0x3E8C_247A_85FE_81EF),
        (0x3FFF_FFFF_FFFF_FFCD, 0x3E8C_6CE3_2298_2A33),
        (0x3FFF_FFFF_FFFF_FFCC, 0x3E8C_B495_1B55_8D0B),
        (0x3FFF_FFFF_FFFF_FFCB, 0x3E8C_FB95_BB9D_CC00),
        (0x3FFF_FFFF_FFFF_FFCA, 0x3E8D_41EA_0E98_AF84),
        (0x3FFF_FFFF_FFFF_FFC9, 0x3E8D_8796_E35D_DBA5),
        (0x3FFF_FFFF_FFFF_FFC8, 0x3E8D_CCA0_D0CB_F3FA),
        (0x3FFF_FFFF_FFFF_FFC7, 0x3E8E_110C_3910_5FA1),
        (0x3FFF_FFFF_FFFF_FFC6, 0x3E8E_54DD_4CE7_5F10),
        (0x3FFF_FFFF_FFFF_FFC5, 0x3E8E_9818_0E9B_47E3),
        (0x3FFF_FFFF_FFFF_FFC4, 0x3E8E_DAC0_54C8_F93D),
        (0x3FFF_FFFF_FFFF_FFC3, 0x3E8F_1CD9_CCEE_F22A),
        (0x3FFF_FFFF_FFFF_FFC2, 0x3E8F_5E67_FDCB_DF34),
        (0x3FFF_FFFF_FFFF_FFC1, 0x3E8F_9F6E_4990_F217),
        (0x3FFF_FFFF_FFFF_FFC0, 0x3E8F_DFEF_EFEB_E3C5),
        (0x3FFF_FFFF_FFFF_FFBF, 0x3E90_0FF8_07F6_0DE2),
        (0x3FFF_FFFF_FFFF_FFBE, 0x3E90_2FB8_D4E3_0F3F),
        (0x3FFF_FFFF_FFFF_FFBD, 0x3E90_4F3B_D03C_0A5B),
        (0x3FFF_FFFF_FFFF_FFBC, 0x3E90_6E82_5DA8_FC22),
        (0x3FFF_FFFF_FFFF_FFBB, 0x3E90_8D8D_D3B1_D9A1),
        (0x3FFF_FFFF_FFFF_FFBA, 0x3E90_AC5F_7C69_A3BF),
        (0x3FFF_FFFF_FFFF_FFB9, 0x3E90_CAF8_960E_7103),
        (0x3FFF_FFFF_FFFF_FFB8, 0x3E90_E95A_539F_4922),
        (0x3FFF_FFFF_FFFF_FFB7, 0x3E91_0785_DD68_9A1E),
        (0x3FFF_FFFF_FFFF_FFB6, 0x3E91_257C_5187_FCFE),
        (0x3FFF_FFFF_FFFF_FFB5, 0x3E91_433E_C467_EFF0),
        (0x3FFF_FFFF_FFFF_FFB4, 0x3E91_60CE_4134_1D69),
        (0x3FFF_FFFF_FFFF_FFB3, 0x3E91_7E2B_CA46_BAAE),
        (0x3FFF_FFFF_FFFF_FFB2, 0x3E91_9B58_598F_7C94),
        (0x3FFF_FFFF_FFFF_FFB1, 0x3E91_B854_E0F4_9695),
        (0x3FFF_FFFF_FFFF_FFB0, 0x3E91_D522_4AAE_2ED6),
        (0x3FFF_FFFF_FFFF_FFAF, 0x3E91_F1C1_799C_A8F3),
        (0x3FFF_FFFF_FFFF_FFAE, 0x3E92_0E33_499A_219D),
        (0x3FFF_FFFF_FFFF_FFAD, 0x3E92_2A78_8FC7_6DD9),
        (0x3FFF_FFFF_FFFF_FFAC, 0x3E92_4692_1AD4_EA3C),
        (0x3FFF_FFFF_FFFF_FFAB, 0x3E92_6280_B347_6089),
        (0x3FFF_FFFF_FFFF_FFAA, 0x3E92_7E45_1BB9_44B6),
        (0x3FFF_FFFF_FFFF_FFA9, 0x3E92_99E0_1118_8568),
        (0x3FFF_FFFF_FFFF_FFA8, 0x3E92_B552_4AE1_2780),
        (0x3FFF_FFFF_FFFF_FFA7, 0x3E92_D09C_7B54_E031),
        (0x3FFF_FFFF_FFFF_FFA6, 0x3E92_EBBF_4FAF_DD3D),
        (0x3FFF_FFFF_FFFF_FFA5, 0x3E93_06BB_705A_E7B5),
        (0x3FFF_FFFF_FFFF_FFA4, 0x3E93_2191_811B_0A32),
        (0x3FFF_FFFF_FFFF_FFA3, 0x3E93_3C42_213E_E0BB),
        (0x3FFF_FFFF_FFFF_FFA2, 0x3E93_56CD_EBC9_B5D3),
        (0x3FFF_FFFF_FFFF_FFA1, 0x3E93_7135_779C_8DBC),
        (0x3FFF_FFFF_FFFF_FFA0, 0x3E93_8B79_579D_3E9B),
        (0x3FFF_FFFF_FFFF_FF9F, 0x3E93_A59A_1ADB_B248),
        (0x3FFF_FFFF_FFFF_FF9E, 0x3E93_BF98_4CB5_6C68),
        (0x3FFF_FFFF_FFFF_FF9D, 0x3E93_D974_74F7_6DE2),
        (0x3FFF_FFFF_FFFF_FF9C, 0x3E93_F32F_17FE_8CF4),
        (0x3FFF_FFFF_FFFF_FF9B, 0x3E94_0CC8_B6D6_57B1),
        (0x3FFF_FFFF_FFFF_FF9A, 0x3E94_2641_CF56_9561),
        (0x3FFF_FFFF_FFFF_FF99, 0x3E94_3F9A_DC3F_79BD),
        (0x3FFF_FFFF_FFFF_FF98, 0x3E94_58D4_5554_9C09),
        (0x3FFF_FFFF_FFFF_FF97, 0x3E94_71EE_AF76_C2B5),
        (0x3FFF_FFFF_FFFF_FF96, 0x3E94_8AEA_5CBC_934D),
        (0x3FFF_FFFF_FFFF_FF95, 0x3E94_A3C7_CC8A_3578),
        (0x3FFF_FFFF_FFFF_FF94, 0x3E94_BC87_6BA7_F6DA),
        (0x3FFF_FFFF_FFFF_FF93, 0x3E94_D529_A457_FCE9),
        (0x3FFF_FFFF_FFFF_FF92, 0x3E94_EDAE_DE6B_10EC),
        (0x3FFF_FFFF_FFFF_FF91, 0x3E95_0617_7F54_91A8),
        (0x3FFF_FFFF_FFFF_FF90, 0x3E95_1E63_EA3D_959D),
        (0x3FFF_FFFF_FFFF_FF8F, 0x3E95_3694_8017_47FC),
        (0x3FFF_FFFF_FFFF_FF8E, 0x3E95_4EA9_9FAC_89FC),
        (0x3FFF_FFFF_FFFF_FF8D, 0x3E95_66A3_A5B2_E19E),
        (0x3FFF_FFFF_FFFF_FF8C, 0x3E95_7E82_ECDA_BE79),
        (0x3FFF_FFFF_FFFF_FF8B, 0x3E95_9647_CDDF_1C91),
        (0x3FFF_FFFF_FFFF_FF8A, 0x3E95_ADF2_9F94_8CE6),
        (0x3FFF_FFFF_FFFF_FF89, 0x3E95_C583_B6F7_AAEF),
        (0x3FFF_FFFF_FFFF_FF88, 0x3E95_DCFB_673B_05CA),
    ];
    for (x, y) in cases {
        let (x, y) = (f64::from_bits(x), f64::from_bits(y));
        assert_bits(hypot(x, y), 0x3FFF_FFFF_FFFF_FFFF);
        for k in [-900, 200, 1022] {
            same_as_engine(x * pow2(k), y * pow2(k));
        }
    }
}
