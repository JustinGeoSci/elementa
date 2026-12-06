// tests/algebraic/pown.rs

//! The shipped tests for `empirical::pown`: every special-value row, the
//! one-operation cases, powers of two over the whole exponent range with
//! the one tie, the ties of the exact regime, the published worst cases for
//! n = 458 and n = 952 at several exponents, the exact regime's edges, both
//! sides of every coarse range shortcut, the largest and most negative n
//! on the doubles beside ±1, and oddness and parity on every case.

use elementa::f64::empirical::pown;

const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;
const INF: u64 = 0x7FF0_0000_0000_0000;
const SIGN: u64 = 1 << 63;

/// Named cases: (x's bits, n, the correctly rounded xⁿ's bits).
const CASES: [(u64, i64, u64); 44] = [
    // Kornerup et al.'s worst case for n = 458 (rounding bit 1, then 61
    // zeros), in four binades.
    (0x3FF0_F38C_FAAC_B71A, 458, 0x4251_F0B0_876B_A026),
    (0x3FE0_F38C_FAAC_B71A, 458, 0x25B1_F0B0_876B_A026),
    (0x3FD0_F38C_FAAC_B71A, 458, 0x0911_F0B0_876B_A026),
    (0x4000_F38C_FAAC_B71A, 458, 0x5EF1_F0B0_876B_A026),
    // The Handbook's worst case for n = 952 (rounding bit 1, then 63
    // zeros), in two binades.
    (0x3FF5_C692_02D4_6821, 952, 0x5A63_B993_E08A_AD27),
    (0x3FE5_C692_02D4_6821, 952, 0x1EE3_B993_E08A_AD27),
    // The n = 458 significand with small n and subnormal or zero results.
    (0x2A10_F38C_FAAC_B71A, 3, 0x0000_0000_0130_6F55),
    (0x3280_F38C_FAAC_B71A, 5, 0x0000_0000_0000_0001),
    (0x34B0_F38C_FAAC_B71A, 6, 0x0000_0000_0000_0000),
    (0x39B0_F38C_FAAC_B71A, 11, 0x0000_0000_0000_0000),
    // The exact regime's edges for b = 53 (x = 2 − 2⁻⁵², whose powers have
    // exactly 53·N bits): n ≤ 38 and n ≥ −37 exact, one step further not.
    (0x3FFF_FFFF_FFFF_FFFF, 38, 0x424F_FFFF_FFFF_FFDA),
    (0x3FFF_FFFF_FFFF_FFFF, 39, 0x425F_FFFF_FFFF_FFD9),
    (0x3FFF_FFFF_FFFF_FFFF, -37, 0x3DA0_0000_0000_0013),
    (0x3FFF_FFFF_FFFF_FFFF, -38, 0x3D90_0000_0000_0013),
    // ... and for b = 2 (x = 0.75 = 3·2⁻²): the stated reach n ≤ 1,024 and
    // n ≥ −997, and the true one, n ≤ 1,292 and n ≥ −1,258.
    (0x3FE8_0000_0000_0000, 1024, 0x2560_048C_1725_47C4),
    (0x3FE8_0000_0000_0000, 1025, 0x2558_06D2_22B7_EBA7),
    (0x3FE8_0000_0000_0000, 1292, 0x1E6B_504C_4201_08C6),
    (0x3FE8_0000_0000_0000, 1293, 0x1E64_7C39_3180_C695),
    (0x3FE8_0000_0000_0000, -997, 0x59CB_B603_FC46_C3F4),
    (0x3FE8_0000_0000_0000, -998, 0x59D2_7957_FD84_82A3),
    (0x3FE8_0000_0000_0000, -1258, 0x6091_5A8E_36F3_A60A),
    (0x3FE8_0000_0000_0000, -1259, 0x6097_2368_4944_DD63),
    // Both sides of each coarse range shortcut, on the doubles beside a
    // power of two: the side the shortcut takes, then the side it leaves.
    (0x4000_0000_0000_0001, 1024, INF),
    (0x4000_0000_0000_0001, 1023, 0x7FE0_0000_0000_03FF),
    (0x4020_0000_0000_0001, 342, INF),
    (0x4020_0000_0000_0001, 341, 0x7FE0_0000_0000_0155),
    (0x3FCF_FFFF_FFFF_FFFF, 538, 0),
    (0x3FCF_FFFF_FFFF_FFFF, 537, 0x0000_0000_0000_0001),
    (0x3FDF_FFFF_FFFF_FFFF, -1024, INF),
    (0x3FDF_FFFF_FFFF_FFFF, -1023, 0x7FE0_0000_0000_0200),
    (0x4000_0000_0000_0001, -1075, 0),
    (0x4000_0000_0000_0001, -1074, 0x0000_0000_0000_0001),
    // The largest and most negative n on the doubles beside 1.
    (0x3FF0_0000_0000_0001, i64::MAX, INF),
    (0x3FEF_FFFF_FFFF_FFFF, i64::MAX, 0),
    (0x3FF0_0000_0000_0001, -i64::MAX, 0),
    (0x3FEF_FFFF_FFFF_FFFF, -i64::MAX, INF),
    (0x3FF0_0000_0000_0001, i64::MIN, 0),
    (0x3FEF_FFFF_FFFF_FFFF, i64::MIN, INF),
    (0x3FF0_0000_0000_0001, 1 << 40, 0x3FF0_0100_0800_2AAB),
    (0x3FEF_FFFF_FFFF_FFFF, 1 << 40, 0x3FEF_FF00_03FF_F555),
    (0x3FF0_0000_0000_0001, -(1 << 40), 0x3FEF_FE00_0FFF_AAAC),
    (0x3FEF_FFFF_FFFF_FFFF, -(1 << 40), 0x3FF0_0080_0200_0555),
    (0x3FF0_0000_0000_0001, (1 << 40) + 1, 0x3FF0_0100_0800_2AAC),
    (0x3FEF_FFFF_FFFF_FFFF, -(1 << 40) - 1, 0x3FF0_0080_0200_0556),
];

fn check(x_bits: u64, n: i64, want: u64) {
    let got = pown(f64::from_bits(x_bits), n).to_bits();
    assert_eq!(
        got, want,
        "pown({x_bits:#018X}, {n}) = {got:#018X}, want {want:#018X}"
    );
}

/// x and −x: the result's sign is x's for odd n and + for even n, and the
/// negation is exact, so the bits differ in the sign bit alone.
fn check_signed(x_bits: u64, n: i64, want: u64) {
    check(x_bits, n, want);
    let flip = if n.unsigned_abs() & 1 == 1 { SIGN } else { 0 };
    check(x_bits ^ SIGN, n, want ^ flip);
}

#[test]
fn pown_zero_exponent_gives_one_for_every_x() {
    for x in [
        0x0000_0000_0000_0000_u64,
        SIGN,
        INF,
        INF | SIGN,
        CANONICAL_NAN,
        0x7FF4_0000_0000_BEEF,
        0xFFFF_FFFF_FFFF_FFFF,
        0x0000_0000_0000_0001,
        0x4009_21FB_5444_2D18,
    ] {
        check(x, 0, 0x3FF0_0000_0000_0000);
    }
}

#[test]
fn pown_nan_gives_the_canonical_nan() {
    for x in [CANONICAL_NAN, 0x7FF4_0000_0000_BEEF, 0xFFF8_0000_0000_0001] {
        for n in [1, -1, 2, -2, 3, i64::MAX, i64::MIN] {
            check(x, n, CANONICAL_NAN);
        }
    }
}

#[test]
fn pown_zeros_and_infinities_follow_annex_f() {
    // pown(±0, n): odd n < 0 → ±∞, even n < 0 → +∞, odd n > 0 → ±0,
    // even n > 0 → +0; pown(±∞, n) = pown(±0, −n) by parity and sign.
    for n in [1, 3, 5, 1001, i64::MAX] {
        check_signed(0, n, 0);
        check_signed(0, -n, INF);
        check_signed(INF, n, INF);
        check_signed(INF, -n, 0);
    }
    for n in [2, 4, 1000, i64::MAX - 1, i64::MIN] {
        if n > 0 {
            check_signed(0, n, 0);
            check_signed(INF, n, INF);
            check_signed(0, -n, INF);
            check_signed(INF, -n, 0);
        } else {
            check_signed(0, n, INF);
            check_signed(INF, n, 0);
        }
    }
}

#[test]
fn pown_one_operation_cases_match_ieee() {
    for x in [
        1.5,
        -3.0e-200,
        7.0e150,
        0.1,
        5e-324,
        -1.797_693_134_862_315_7e308,
    ] {
        assert_eq!(pown(x, 1).to_bits(), x.to_bits());
        assert_eq!(pown(x, 2).to_bits(), (x * x).to_bits());
        assert_eq!(pown(x, -1).to_bits(), (1.0 / x).to_bits());
    }
}

/// 2ᵀ rounded: exact in range, +∞ above, 0 below; T = −1075 ties to 0.
fn pow2_bits(t: i128) -> u64 {
    if t >= 1024 {
        INF
    } else if t >= -1022 {
        u64::try_from(t + 1023).expect("field") << 52
    } else if t >= -1074 {
        1 << (t + 1074)
    } else {
        0
    }
}

#[test]
fn pown_powers_of_two_over_the_whole_range() {
    let es: [i128; 12] = [
        -1074, -1073, -1050, -1022, -537, -2, -1, 1, 2, 10, 511, 1023,
    ];
    let ns: [i64; 14] = [
        -1075, -538, -3, -2, 2, 3, 4, 5, 7, 215, 537, 1023, 1024, 1075,
    ];
    for e in es {
        let x_bits = pow2_bits(e);
        for n in ns {
            check_signed(x_bits, n, pow2_bits(e * i128::from(n)));
        }
    }
    // The one tie, 2⁻¹⁰⁷⁵, between 0 and the least subnormal, goes to the
    // even 0; its neighbors 2⁻¹⁰⁷⁴ and 2⁻¹⁰⁷⁶ round as themselves and to 0.
    let x = f64::from_bits(pow2_bits(-215));
    assert_eq!(pown(x, 5).to_bits(), 0);
    assert_eq!(pown(f64::from_bits(pow2_bits(-537)), 2).to_bits(), 1);
    assert_eq!(pown(f64::from_bits(pow2_bits(-1074)), -1).to_bits(), INF);
    assert_eq!(pown(0.5, 1075).to_bits(), 0);
    assert_eq!(pown(0.5, 1074).to_bits(), 1);
    assert_eq!(pown(2.0, -1076).to_bits(), 0);
    assert_eq!(pown(-2.0, -1075).to_bits(), SIGN);
}

#[test]
fn pown_ties_round_to_even_exactly() {
    // 3³⁴ = 16,677,181,699,666,569 is odd with 54 bits: a midpoint, which
    // rounds to the even 16,677,181,699,666,568.
    check_signed(
        0x4008_0000_0000_0000,
        34,
        16_677_181_699_666_568_f64.to_bits(),
    );
    // (3·2⁻²¹⁵)⁵ = 243·2⁻¹⁰⁷⁵: 121.5 units of 2⁻¹⁰⁷⁴, to the even 122.
    check_signed(0x3298_0000_0000_0000, 5, 122);
    // (3·2⁻⁴³)²⁵ = 3²⁵·2⁻¹⁰⁷⁵: 423,644,304,721.5 units, to the even
    // 423,644,304,722.
    check_signed(0x3D58_0000_0000_0000, 25, 423_644_304_722);
}

#[test]
fn pown_named_cases_are_correctly_rounded() {
    for (x, n, want) in CASES {
        check_signed(x, n, want);
    }
}

#[test]
fn pown_is_odd_or_even_bit_for_bit() {
    // Over a spread of x and n, pown(−x, n) is pown(x, n) with its sign
    // flipped for odd n and unchanged for even n, overflow, underflow, and
    // subnormal results included.
    let xs = [
        1.000_000_1,
        0.9,
        3.7e-5,
        1.0e10,
        f64::MIN_POSITIVE * 1.5,
        5e-324 * 3.0,
    ];
    for x in xs {
        for n in [-41_i64, -40, -7, -6, 3, 4, 37, 38, 39, 1000, 1001] {
            let a = pown(x, n).to_bits();
            let b = pown(-x, n).to_bits();
            let flip = if n & 1 == 1 { SIGN } else { 0 };
            assert_eq!(b, a ^ flip, "x = {x:e}, n = {n}");
        }
    }
}
