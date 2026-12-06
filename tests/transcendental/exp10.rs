// tests/transcendental/exp10.rs

//! The shipped tests for `exp10`: special values, the tiny band and its
//! thresholds, the overflow, zero, least-subnormal, and normal seams
//! (several doubles on each side of every threshold, against results
//! decided by an independent multiple-precision oracle), the 23 exact
//! powers with the halfway case at x = 23, the published worst cases of
//! the Handbook of Floating-Point Arithmetic (2010, Table 12.10, p. 451),
//! and a selection of the CORE-MATH `exp10.wc` hard cases (commit
//! `48b66d27`), the subnormal-result range included.

use elementa::f64::exp10;

const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

fn check(x_bits: u64, want_bits: u64) {
    let got = exp10(f64::from_bits(x_bits)).to_bits();
    assert_eq!(
        got, want_bits,
        "exp10({x_bits:#018X}) = {got:#018X}, want {want_bits:#018X}"
    );
}

#[test]
fn exp10_nan_inputs_give_the_canonical_nan() {
    for bits in [
        0x7FF8_0000_0000_0000_u64, // quiet NaN
        0xFFF8_0000_0000_0000,     // negative quiet NaN
        0x7FF8_0000_0000_BEEF,     // payload
        0x7FF0_0000_0000_0001,     // signaling pattern
        0xFFFF_FFFF_FFFF_FFFF,     // all ones
    ] {
        check(bits, CANONICAL_NAN);
    }
}

#[test]
fn exp10_zero_gives_one_for_both_signs() {
    check(0x0000_0000_0000_0000, 0x3FF0_0000_0000_0000);
    check(0x8000_0000_0000_0000, 0x3FF0_0000_0000_0000);
}

#[test]
fn exp10_infinite_arguments() {
    check(0x7FF0_0000_0000_0000, 0x7FF0_0000_0000_0000); // 10^inf = inf
    check(0xFFF0_0000_0000_0000, 0x0000_0000_0000_0000); // 10^-inf = +0
}

#[test]
fn exp10_tiny_band_rounds_by_the_rule() {
    // |x| < 2^-54: 1, the next double above 1, or the next below it, split
    // at the two thresholds (the rustdoc's inequalities); the band's edges
    // +-2^-54 run through the full path.
    // Inside both thresholds the result is 1; the first double past each
    // threshold gives the neighbor of 1 on its side (the seam test below
    // walks several doubles across each threshold).
    for bits in [
        0x0000_0000_0000_0001_u64, // the smallest subnormal
        0x8000_0000_0000_0001,
        0x3C8B_CB7B_1526_E50D, // the positive threshold
        0xBC7B_CB7B_1526_E50E, // the negative threshold
    ] {
        check(bits, 0x3FF0_0000_0000_0000);
    }
    check(0x3C8B_CB7B_1526_E50E, 0x3FF0_0000_0000_0001); // just past it: up
    check(0xBC7B_CB7B_1526_E50F, 0x3FEF_FFFF_FFFF_FFFF); // just past it: down
}

#[test]
fn exp10_exact_powers_and_the_halfway_case() {
    // 10^k is a double for k = 0..=22; 10^23 lies exactly halfway between
    // two doubles (5^23 is odd and 54 bits long) and rounds to even.
    let mut p: u128 = 1;
    for k in 0..=22_u32 {
        #[allow(
            clippy::cast_precision_loss,
            reason = "10^k has at most 52 significant bits here"
        )]
        let d = p as f64;
        check(f64::from(k).to_bits(), d.to_bits());
        p *= 10;
    }
    check(23.0_f64.to_bits(), 0x44B5_2D02_C7E1_4AF6);
}

#[test]
fn exp10_seams_match_the_oracle() {
    // Several doubles on each side of every threshold: the overflow edge,
    // the zero and least-subnormal edges, the normal seam, both tiny-band
    // thresholds, the band's edges, and the integers 1, 22, and 23 with
    // their neighbors.
    for (x, want) in [
        (0x4073_4413_509F_79FE, 0x7FEF_FFFF_FFFF_FBA1),
        (0x4073_4413_509F_79FF, 0x7FF0_0000_0000_0000),
        (0x4073_4413_509F_79FD, 0x7FEF_FFFF_FFFF_F706),
        (0x4073_4413_509F_7A00, 0x7FF0_0000_0000_0000),
        (0x4073_4413_509F_79FC, 0x7FEF_FFFF_FFFF_F26B),
        (0x4073_4413_509F_7A01, 0x7FF0_0000_0000_0000),
        (0x4073_4413_509F_79FB, 0x7FEF_FFFF_FFFF_EDD0),
        (0xC074_39B7_46E3_6B53, 0x0000_0000_0000_0000),
        (0xC074_39B7_46E3_6B52, 0x0000_0000_0000_0001),
        (0xC074_39B7_46E3_6B54, 0x0000_0000_0000_0000),
        (0xC074_39B7_46E3_6B51, 0x0000_0000_0000_0001),
        (0xC074_39B7_46E3_6B55, 0x0000_0000_0000_0000),
        (0xC074_39B7_46E3_6B50, 0x0000_0000_0000_0001),
        (0xC074_39B7_46E3_6B56, 0x0000_0000_0000_0000),
        (0xC074_34E6_420F_4373, 0x0000_0000_0000_0001),
        (0xC074_34E6_420F_4372, 0x0000_0000_0000_0001),
        (0xC074_34E6_420F_4374, 0x0000_0000_0000_0001),
        (0xC074_34E6_420F_4371, 0x0000_0000_0000_0001),
        (0xC074_34E6_420F_4375, 0x0000_0000_0000_0001),
        (0xC074_34E6_420F_4370, 0x0000_0000_0000_0001),
        (0xC074_34E6_420F_4376, 0x0000_0000_0000_0001),
        (0xC073_3A71_46F7_2A41, 0x0010_0000_0000_0231),
        (0xC073_3A71_46F7_2A40, 0x0010_0000_0000_047E),
        (0xC073_3A71_46F7_2A42, 0x000F_FFFF_FFFF_FFE3),
        (0xC073_3A71_46F7_2A3F, 0x0010_0000_0000_06CC),
        (0xC073_3A71_46F7_2A43, 0x000F_FFFF_FFFF_FD96),
        (0xC073_3A71_46F7_2A3E, 0x0010_0000_0000_0919),
        (0xC073_3A71_46F7_2A44, 0x000F_FFFF_FFFF_FB49),
        (0x3C8B_CB7B_1526_E50D, 0x3FF0_0000_0000_0000),
        (0x3C8B_CB7B_1526_E50E, 0x3FF0_0000_0000_0001),
        (0x3C8B_CB7B_1526_E50C, 0x3FF0_0000_0000_0000),
        (0x3C8B_CB7B_1526_E50F, 0x3FF0_0000_0000_0001),
        (0x3C8B_CB7B_1526_E50B, 0x3FF0_0000_0000_0000),
        (0x3C8B_CB7B_1526_E510, 0x3FF0_0000_0000_0001),
        (0x3C8B_CB7B_1526_E50A, 0x3FF0_0000_0000_0000),
        (0xBC7B_CB7B_1526_E50E, 0x3FF0_0000_0000_0000),
        (0xBC7B_CB7B_1526_E50D, 0x3FF0_0000_0000_0000),
        (0xBC7B_CB7B_1526_E50F, 0x3FEF_FFFF_FFFF_FFFF),
        (0xBC7B_CB7B_1526_E50C, 0x3FF0_0000_0000_0000),
        (0xBC7B_CB7B_1526_E510, 0x3FEF_FFFF_FFFF_FFFF),
        (0xBC7B_CB7B_1526_E50B, 0x3FF0_0000_0000_0000),
        (0xBC7B_CB7B_1526_E511, 0x3FEF_FFFF_FFFF_FFFF),
        (0x3C90_0000_0000_0000, 0x3FF0_0000_0000_0001),
        (0x3C90_0000_0000_0001, 0x3FF0_0000_0000_0001),
        (0x3C8F_FFFF_FFFF_FFFF, 0x3FF0_0000_0000_0001),
        (0x3C90_0000_0000_0002, 0x3FF0_0000_0000_0001),
        (0x3C8F_FFFF_FFFF_FFFE, 0x3FF0_0000_0000_0001),
        (0x3C90_0000_0000_0003, 0x3FF0_0000_0000_0001),
        (0x3C8F_FFFF_FFFF_FFFD, 0x3FF0_0000_0000_0001),
        (0xBC90_0000_0000_0000, 0x3FEF_FFFF_FFFF_FFFF),
        (0xBC8F_FFFF_FFFF_FFFF, 0x3FEF_FFFF_FFFF_FFFF),
        (0xBC90_0000_0000_0001, 0x3FEF_FFFF_FFFF_FFFF),
        (0xBC8F_FFFF_FFFF_FFFE, 0x3FEF_FFFF_FFFF_FFFF),
        (0xBC90_0000_0000_0002, 0x3FEF_FFFF_FFFF_FFFF),
        (0xBC8F_FFFF_FFFF_FFFD, 0x3FEF_FFFF_FFFF_FFFF),
        (0xBC90_0000_0000_0003, 0x3FEF_FFFF_FFFF_FFFF),
        (0x4037_0000_0000_0000, 0x44B5_2D02_C7E1_4AF6),
        (0x4037_0000_0000_0001, 0x44B5_2D02_C7E1_4B27),
        (0x4036_FFFF_FFFF_FFFF, 0x44B5_2D02_C7E1_4AC6),
        (0x4037_0000_0000_0002, 0x44B5_2D02_C7E1_4B58),
        (0x4036_FFFF_FFFF_FFFE, 0x44B5_2D02_C7E1_4A95),
        (0x4037_0000_0000_0003, 0x44B5_2D02_C7E1_4B89),
        (0x4036_FFFF_FFFF_FFFD, 0x44B5_2D02_C7E1_4A64),
        (0x4036_0000_0000_0000, 0x4480_F0CF_064D_D592),
        (0x4036_0000_0000_0001, 0x4480_F0CF_064D_D5B9),
        (0x4035_FFFF_FFFF_FFFF, 0x4480_F0CF_064D_D56B),
        (0x4036_0000_0000_0002, 0x4480_F0CF_064D_D5E0),
        (0x4035_FFFF_FFFF_FFFE, 0x4480_F0CF_064D_D544),
        (0x4036_0000_0000_0003, 0x4480_F0CF_064D_D607),
        (0x4035_FFFF_FFFF_FFFD, 0x4480_F0CF_064D_D51D),
        (0x3FF0_0000_0000_0000, 0x4024_0000_0000_0000),
        (0x3FF0_0000_0000_0001, 0x4024_0000_0000_0003),
        (0x3FEF_FFFF_FFFF_FFFF, 0x4023_FFFF_FFFF_FFFF),
        (0x3FF0_0000_0000_0002, 0x4024_0000_0000_0006),
        (0x3FEF_FFFF_FFFF_FFFE, 0x4023_FFFF_FFFF_FFFD),
        (0x3FF0_0000_0000_0003, 0x4024_0000_0000_0009),
        (0x3FEF_FFFF_FFFF_FFFD, 0x4023_FFFF_FFFF_FFFC),
    ] {
        check(x, want);
    }
}

#[test]
fn exp10_handbook_worst_cases() {
    // Every exp10 row of Table 12.10 (p. 451), the worst cases over the
    // normal-result range.
    for (x, want) in [
        (0x3CED_F760_B2CD_EED3, 0x3FF0_0000_0000_0023),
        (0x3E5A_83B1_CF77_9890, 0x3FF0_0000_0F43_4FAA),
        (0x3F57_C3DD_D23A_C8CA, 0x3FF0_0DB4_0291_E4F5),
        (0x3FDA_A6E0_810A_7C29, 0x4004_DEC1_73D5_0B3E),
        (0x3FDD_7D27_1AB4_EEB4, 0x4007_1CE4_72EB_84C8),
        (0x3FF7_5F49_C6AD_3BAD, 0x403C_E41D_8FA6_65FA),
        (0xBFE1_416C_72A5_88A6, 0x3FD2_7D83_8F22_D0A0),
        (0xBDFF_28E0_E255_74A5, 0x3FEF_FFFF_FF70_811E),
    ] {
        check(x, want);
    }
}

#[test]
fn exp10_hard_cases_from_the_published_data() {
    // A fixed selection of the CORE-MATH exp10.wc list (commit 48b66d27),
    // spread over the file, with four cases whose results are subnormal.
    for (x, want) in [
        (0x3F00_0292_F9DA_1150, 0x3FF0_0049_BB4B_81ED),
        (0x3D49_3067_8B2B_39E0, 0x3FF0_0000_0000_0740),
        (0x3F3C_0704_18C4_56EF, 0x3FF0_0409_138D_4898),
        (0x404B_152E_1833_45E9, 0x4B2E_908F_5344_64D6),
        (0xBD68_4DEB_7E3C_F9E7, 0x3FEF_FFFF_FFFF_C809),
        (0xBF56_F7C6_D633_37AE, 0x3FEF_E599_9209_2623),
        (0xC059_A879_5B5A_0377, 0x2AA0_B56A_5C15_DC58),
        (0xC05D_A5B1_0D86_89FD, 0x2750_A267_4040_67FB),
        (0xC073_3569_B979_26A9, 0x0020_7F83_6CC5_05E3),
        (0xC074_1367_9A52_9B4F, 0x0000_0000_0000_007C),
        (0xC073_A387_C4AF_4255, 0x0000_0000_4895_D88F),
        (0xC073_3A71_46F7_2A40, 0x0010_0000_0000_047E),
    ] {
        check(x, want);
    }
}
