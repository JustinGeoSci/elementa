// tests/algebraic/rootn.rs

//! The shipped tests for `empirical::rootn`: every special-value row, n = ±1
//! as one IEEE operation, n = 2, −2, and 3 against `sqrt`, `rsqrt`, and
//! `cbrt` (the −0 rows included), exact roots and their neighbors,
//! constructed cases next to a midpoint, the exact regime's edges, the
//! near-1 rule's edge, n near the ends of `i64`, and oddness for odd n, bit
//! for bit. The named cases' expected bits were decided by exact integer
//! arithmetic.

use elementa::f64::empirical::rootn;
use elementa::f64::{cbrt, rsqrt, sqrt};

const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;
const INF: u64 = 0x7FF0_0000_0000_0000;
const SIGN: u64 = 1 << 63;

/// Named cases: (x's bits, n, the correctly rounded root's bits).
const CASES: [(u64, i64, u64); 102] = [
    // Exact roots x = cᴺ (3³³, 5²², 2⁻¹⁰³⁶, 2⁻¹⁰⁷⁴, and 7¹⁸) and the double nearest 1.5³⁷, each with both neighbors of x, for n and −n; the root keeps its sign for x < 0.
    (0x4333_BFEF_A65A_BB83, 33, 0x4008_0000_0000_0000),
    (0x4333_BFEF_A65A_BB83, -33, 0x3FD5_5555_5555_5555),
    (0x4333_BFEF_A65A_BB82, 33, 0x4008_0000_0000_0000),
    (0x4333_BFEF_A65A_BB82, -33, 0x3FD5_5555_5555_5555),
    (0x4333_BFEF_A65A_BB84, 33, 0x4008_0000_0000_0000),
    (0x4333_BFEF_A65A_BB84, -33, 0x3FD5_5555_5555_5555),
    (0x4320_F0CF_064D_D592, 22, 0x4014_0000_0000_0000),
    (0x4320_F0CF_064D_D592, -22, 0x3FC9_9999_9999_999A),
    (0x4320_F0CF_064D_D591, 22, 0x4014_0000_0000_0000),
    (0x4320_F0CF_064D_D591, -22, 0x3FC9_9999_9999_999A),
    (0x4320_F0CF_064D_D593, 22, 0x4014_0000_0000_0000),
    (0x4320_F0CF_064D_D593, -22, 0x3FC9_9999_9999_999A),
    (0x0000_0040_0000_0000, 37, 0x3E30_0000_0000_0000),
    (0x0000_0040_0000_0000, -37, 0x41B0_0000_0000_0000),
    (0x0000_003F_FFFF_FFFF, 37, 0x3E2F_FFFF_FFFF_FC8A),
    (0x0000_003F_FFFF_FFFF, -37, 0x41B0_0000_0000_01BB),
    (0x0000_0040_0000_0001, 37, 0x3E30_0000_0000_01BB),
    (0x0000_0040_0000_0001, -37, 0x41AF_FFFF_FFFF_FC8A),
    (0x0000_0000_0000_0001, 2, 0x1E60_0000_0000_0000),
    (0x0000_0000_0000_0001, -2, 0x6180_0000_0000_0000),
    (0x0000_0000_0000_0000, 2, 0x0000_0000_0000_0000),
    (0x0000_0000_0000_0000, -2, 0x7FF0_0000_0000_0000),
    (0x0000_0000_0000_0002, 2, 0x1E66_A09E_667F_3BCD),
    (0x0000_0000_0000_0002, -2, 0x6176_A09E_667F_3BCD),
    (0x4317_2422_5834_16C4, 18, 0x401C_0000_0000_0000),
    (0x4317_2422_5834_16C4, -18, 0x3FC2_4924_9249_2492),
    (0x4317_2422_5834_16C3, 18, 0x401C_0000_0000_0000),
    (0x4317_2422_5834_16C3, -18, 0x3FC2_4924_9249_2492),
    (0x4317_2422_5834_16C5, 18, 0x401C_0000_0000_0000),
    (0x4317_2422_5834_16C5, -18, 0x3FC2_4924_9249_2492),
    (0x4148_FEEB_4E8A_D552, 37, 0x3FF8_0000_0000_0000),
    (0x4148_FEEB_4E8A_D552, -37, 0x3FE5_5555_5555_5555),
    (0x4148_FEEB_4E8A_D551, 37, 0x3FF8_0000_0000_0000),
    (0x4148_FEEB_4E8A_D551, -37, 0x3FE5_5555_5555_5555),
    (0x4148_FEEB_4E8A_D553, 37, 0x3FF8_0000_0000_0000),
    (0x4148_FEEB_4E8A_D553, -37, 0x3FE5_5555_5555_5555),
    (0xC333_BFEF_A65A_BB83, 33, 0xC008_0000_0000_0000),
    (0xC333_BFEF_A65A_BB83, -33, 0xBFD5_5555_5555_5555),
    // Constructed near-midpoint cases: x = RN(μⁿ) for a midpoint μ between consecutive doubles, so the root lies within about 2⁻⁵⁴/|n| of μ, relative.
    (0x3FF0_0000_0000_0005, 3, 0x3FF0_0000_0000_0002),
    (0x3FD6_A09E_667F_3BCA, -3, 0x3FF6_A09E_667F_3BCD),
    (0x402F_2D4A_4563_5640, 5, 0x3FFB_B67A_E858_4CAA),
    (0x3FA0_0000_0000_0001, -5, 0x4000_0000_0000_0000),
    (0x4011_7C26_D621_0E71, 7, 0x3FF3_C0CA_428C_59FB),
    (0x3FA1_A25C_D6ED_9097, -7, 0x3FF9_E377_9B97_F4A8),
    (0x3FF0_0000_0000_0014, 13, 0x3FF0_0000_0000_0002),
    (0x3F86_A09E_667F_3BC0, -13, 0x3FF6_A09E_667F_3BCE),
    (0x4105_9FD8_0000_0001, 22, 0x3FFB_B67A_E858_4CAB),
    (0x3E90_0000_0000_0006, -22, 0x3FFF_FFFF_FFFF_FFFF),
    (0x4090_5C75_6E8C_C308, 33, 0x3FF3_C0CA_428C_59FB),
    (0x3E81_07B6_1059_9DDF, -33, 0x3FF9_E377_9B97_F4A8),
    (0x3FF0_0000_0000_0036, 36, 0x3FF0_0000_0000_0001),
    (0x3ECF_FFFF_FFFF_FFD0, -36, 0x3FF6_A09E_667F_3BCE),
    (0x41C3_FF91_516B_ABC5, 37, 0x3FFB_B67A_E858_4CAA),
    (0x3DA0_0000_0000_0009, -37, 0x4000_0000_0000_0000),
    (0x40A7_7630_DD1A_AAAE, 38, 0x3FF3_C0CA_428C_59FC),
    (0x3E48_91D6_AE7B_C396, -38, 0x3FF9_E377_9B97_F4A9),
    (0x3FF0_0000_0000_0096, 100, 0x3FF0_0000_0000_0001),
    (0x3CCF_FFFF_FFFF_FF7C, -100, 0x3FF6_A09E_667F_3BCD),
    (0x7176_55D2_CE05_641E, 1000, 0x3FFB_B67A_E858_4CAA),
    (0x0170_0000_0000_00FA, -1000, 0x4000_0000_0000_0000),
    // The exact regime's edges for n > 0: N = 37 is exact for every x, and N = 38 with the significand of all ones is past it.
    (0x423F_FFFF_FFFF_FFDB, 37, 0x3FFF_FFFF_FFFF_FFFF),
    (0x424F_FFFF_FFFF_FFDA, 38, 0x3FFF_FFFF_FFFF_FFFF),
    // For n < 0 with b = 53: N = 36 exact, N = 37 past the reach (a root just below 2).
    (0x3DB0_0000_03F2_1151, -36, 0x3FFF_FFFF_FFC7_E298),
    (0x3DA0_0000_0000_0013, -37, 0x3FFF_FFFF_FFFF_FFFF),
    // For n < 0 with b = 50: N = 37 exact for every x, N = 38 past it.
    (0x3FFF_FFFF_FFFF_FFF8, -37, 0x3FEF_67F6_47B0_3F66),
    (0x3FFF_FFFF_FFFF_FFF8, -38, 0x3FEF_6BED_38CD_377D),
    // The near-1 rule's edge, L·2⁵⁴ = N and one below it, for L = 511, 300, and 1.
    (
        0x5FD0_0000_0000_0000,
        9_205_357_638_345_293_824,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x5FD0_0000_0000_0000,
        -9_205_357_638_345_293_824,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x5FD0_0000_0000_0000,
        9_205_357_638_345_293_823,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x5FD0_0000_0000_0000,
        -9_205_357_638_345_293_823,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x2D3B_3333_3333_3333,
        5_404_319_552_844_595_200,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x2D3B_3333_3333_3333,
        -5_404_319_552_844_595_200,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x2D3B_3333_3333_3333,
        5_404_319_552_844_595_199,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x2D3B_3333_3333_3333,
        -5_404_319_552_844_595_199,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x3FF8_0000_0000_0000,
        18_014_398_509_481_984,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x3FF8_0000_0000_0000,
        -18_014_398_509_481_984,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x3FF8_0000_0000_0000,
        18_014_398_509_481_983,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x3FF8_0000_0000_0000,
        -18_014_398_509_481_983,
        0x3FF0_0000_0000_0000,
    ),
    // Half the near-1 rule's threshold, L·2⁵³ = N with log₂|x| = ∓L or near it: the root leaves 1 where the exact value says so.
    (
        0x2D30_0000_0000_0000,
        2_702_159_776_422_297_600,
        0x3FEF_FFFF_FFFF_FFFF,
    ),
    (
        0x2D30_0000_0000_0000,
        -2_702_159_776_422_297_600,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x52B0_0000_0000_0000,
        2_711_166_975_677_038_592,
        0x3FF0_0000_0000_0000,
    ),
    (
        0x52B0_0000_0000_0000,
        -2_711_166_975_677_038_592,
        0x3FEF_FFFF_FFFF_FFFF,
    ),
    // N near 2⁶³: i64::MAX and i64::MIN + 1 (odd), i64::MIN and i64::MAX − 1 (even), on x near 1 and x = 2^±1000.
    (0x3FF0_0000_0000_0001, i64::MAX, 0x3FF0_0000_0000_0000),
    (0x3FF0_0000_0000_0001, i64::MIN, 0x3FF0_0000_0000_0000),
    (0x3FF0_0000_0000_0001, i64::MAX - 1, 0x3FF0_0000_0000_0000),
    (0x3FF0_0000_0000_0001, i64::MIN + 1, 0x3FF0_0000_0000_0000),
    (0x3FEF_FFFF_FFFF_FFFF, i64::MAX, 0x3FF0_0000_0000_0000),
    (0x3FEF_FFFF_FFFF_FFFF, i64::MIN, 0x3FF0_0000_0000_0000),
    (0x3FEF_FFFF_FFFF_FFFF, i64::MAX - 1, 0x3FF0_0000_0000_0000),
    (0x3FEF_FFFF_FFFF_FFFF, i64::MIN + 1, 0x3FF0_0000_0000_0000),
    (0x7E70_0000_0000_0000, i64::MAX, 0x3FF0_0000_0000_0000),
    (0x7E70_0000_0000_0000, i64::MIN, 0x3FEF_FFFF_FFFF_FFFF),
    (0x7E70_0000_0000_0000, i64::MAX - 1, 0x3FF0_0000_0000_0000),
    (0x7E70_0000_0000_0000, i64::MIN + 1, 0x3FEF_FFFF_FFFF_FFFF),
    (0x0170_0000_0000_0000, i64::MAX, 0x3FEF_FFFF_FFFF_FFFF),
    (0x0170_0000_0000_0000, i64::MIN, 0x3FF0_0000_0000_0000),
    (0x0170_0000_0000_0000, i64::MAX - 1, 0x3FEF_FFFF_FFFF_FFFF),
    (0x0170_0000_0000_0000, i64::MIN + 1, 0x3FF0_0000_0000_0000),
    (0x3FF8_0000_0000_0000, i64::MAX, 0x3FF0_0000_0000_0000),
    (0x3FF8_0000_0000_0000, i64::MIN, 0x3FF0_0000_0000_0000),
    (0x3FF8_0000_0000_0000, i64::MAX - 1, 0x3FF0_0000_0000_0000),
    (0x3FF8_0000_0000_0000, i64::MIN + 1, 0x3FF0_0000_0000_0000),
];

fn check(x_bits: u64, n: i64, want: u64) {
    let got = rootn(f64::from_bits(x_bits), n).to_bits();
    assert_eq!(
        got, want,
        "rootn({x_bits:#018x}, {n}) = {got:#018x}, want {want:#018x}"
    );
}

/// `SplitMix64`, for the seeded samples.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// A positive finite nonzero double of random bits.
    fn x(&mut self) -> f64 {
        loop {
            let x = f64::from_bits(self.next() & 0x7FEF_FFFF_FFFF_FFFF);
            if x > 0.0 {
                return x;
            }
        }
    }
}

#[test]
fn rootn_zero_exponent_and_nan_give_the_canonical_nan() {
    for x in [
        0x0000_0000_0000_0000,
        SIGN,
        0x3FF0_0000_0000_0000,
        0xBFF0_0000_0000_0000,
        INF,
        INF | SIGN,
        CANONICAL_NAN,
        0x7FF8_0000_0000_BEEF,
        0xFFF8_0000_0000_0000,
        0x7FF4_0000_0000_0000,
    ] {
        check(x, 0, CANONICAL_NAN);
    }
    for n in [1, -1, 2, -2, 3, -3, 37, i64::MAX, i64::MIN] {
        for x in [CANONICAL_NAN, 0x7FF8_0000_0000_BEEF, 0xFFF8_0000_0000_0000] {
            check(x, n, CANONICAL_NAN);
        }
    }
}

#[test]
fn rootn_follows_annex_f_at_zeros_and_infinities() {
    for n in [1_i64, 2, 3, 4, 37, 38, i64::MAX, i64::MAX - 1] {
        let odd = n & 1 == 1;
        // ±0 with n > 0: ±0 for odd n, +0 for even n.
        check(0, n, 0);
        check(SIGN, n, if odd { SIGN } else { 0 });
        // ±0 with n < 0: ±∞ for odd n, +∞ for even n.
        check(0, -n, INF);
        check(SIGN, -n, if odd { INF | SIGN } else { INF });
        // +∞: +∞ for n > 0, +0 for n < 0.
        check(INF, n, INF);
        check(INF, -n, 0);
        // −∞: −∞ and −0 for odd n, the canonical NaN for even n.
        check(INF | SIGN, n, if odd { INF | SIGN } else { CANONICAL_NAN });
        check(INF | SIGN, -n, if odd { SIGN } else { CANONICAL_NAN });
    }
    // i64::MIN is even.
    check(0, i64::MIN, INF);
    check(SIGN, i64::MIN, INF);
    check(INF, i64::MIN, 0);
    check(INF | SIGN, i64::MIN, CANONICAL_NAN);
}

#[test]
fn rootn_negative_x_with_even_n_is_nan() {
    for x in [-1.0, -f64::MAX, -f64::from_bits(1), -0.5, -4.0] {
        for n in [2, -2, 4, -4, 38, i64::MAX - 1, i64::MIN] {
            check(f64::to_bits(x), n, CANONICAL_NAN);
        }
    }
}

#[test]
fn rootn_one_operation_cases_match_ieee() {
    let mut rng = Rng(0x0C0D_1001);
    for _ in 0..2000 {
        let x = rng.x();
        for x in [x, -x] {
            assert_eq!(rootn(x, 1).to_bits(), x.to_bits(), "rootn({x:e}, 1)");
            assert_eq!(
                rootn(x, -1).to_bits(),
                (1.0 / x).to_bits(),
                "rootn({x:e}, -1)"
            );
        }
    }
    // 1/x overflows for the least subnormals.
    check(1, -1, INF);
    check(1 | SIGN, -1, INF | SIGN);
}

#[test]
fn rootn_two_minus_two_and_three_match_the_proven_functions() {
    let mut rng = Rng(0x0C0D_1002);
    for _ in 0..2000 {
        let x = rng.x();
        assert_eq!(rootn(x, 2).to_bits(), sqrt(x).to_bits(), "rootn({x:e}, 2)");
        assert_eq!(
            rootn(x, -2).to_bits(),
            rsqrt(x).to_bits(),
            "rootn({x:e}, -2)"
        );
        for x in [x, -x] {
            assert_eq!(rootn(x, 3).to_bits(), cbrt(x).to_bits(), "rootn({x:e}, 3)");
        }
    }
    // The −0 rows, where Annex F differs from sqrt and rsqrt.
    check(SIGN, 2, 0);
    check(SIGN, -2, INF);
    check(SIGN, 3, SIGN);
    assert_eq!(sqrt(-0.0).to_bits(), SIGN);
    assert_eq!(rsqrt(-0.0).to_bits(), INF | SIGN);
}

#[test]
fn rootn_named_cases_are_correctly_rounded() {
    for (x, n, want) in CASES {
        check(x, n, want);
    }
}

#[test]
fn rootn_is_odd_bit_for_bit_for_odd_n() {
    for (x, n, want) in CASES {
        if n & 1 == 1 {
            check(x ^ SIGN, n, want ^ SIGN);
        }
    }
    let mut rng = Rng(0x0C0D_1003);
    for _ in 0..2000 {
        let x = rng.x();
        let n = i64::try_from(rng.next() >> 1).expect("63 bits") | 1;
        for n in [n, -n, i64::try_from(rng.next() % 64).expect("small") | 1] {
            assert_eq!(
                rootn(-x, n).to_bits(),
                rootn(x, n).to_bits() ^ SIGN,
                "rootn(-{x:e}, {n})"
            );
        }
    }
}
