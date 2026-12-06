// tests/transcendental/log10.rs

//! The shipped tests for `log10`: special values, the exact cases
//! log10(10^k) = k with their neighbors, the seams of the reduction
//! (several doubles around 1, 10, 10^22, the subnormal boundary, the
//! halving point near the square root of 2, and the extremes of the
//! domain, against results decided by an independent multiple-precision
//! oracle), the published worst cases of the Handbook of Floating-Point
//! Arithmetic (2010, Table 12.12, p. 453), and a selection of the
//! CORE-MATH `log10.wc` hard cases (commit `48b66d27`).

use elementa::f64::log10;

const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

fn check(x_bits: u64, want_bits: u64) {
    let got = log10(f64::from_bits(x_bits)).to_bits();
    assert_eq!(
        got, want_bits,
        "log10({x_bits:#018X}) = {got:#018X}, want {want_bits:#018X}"
    );
}

#[test]
fn log10_nan_and_negative_inputs_give_the_canonical_nan() {
    for bits in [
        0x7FF8_0000_0000_0000_u64, // quiet NaN
        0xFFF8_0000_0000_0000,     // negative quiet NaN
        0x7FF8_0000_0000_BEEF,     // payload
        0x7FF0_0000_0000_0001,     // signaling pattern
        0xBFF0_0000_0000_0000,     // -1
        0x8000_0000_0000_0001,     // the largest negative subnormal
        0xFFF0_0000_0000_0000,     // -inf
        0xFFEF_FFFF_FFFF_FFFF,     // -MAX
    ] {
        check(bits, CANONICAL_NAN);
    }
}

#[test]
fn log10_zeros_and_infinity() {
    check(0x0000_0000_0000_0000, 0xFFF0_0000_0000_0000); // log10(+0) = -inf
    check(0x8000_0000_0000_0000, 0xFFF0_0000_0000_0000); // log10(-0) = -inf
    check(0x7FF0_0000_0000_0000, 0x7FF0_0000_0000_0000); // log10(inf) = inf
}

#[test]
fn log10_exact_powers_give_integers() {
    // log10(1) = +0, and log10(10^k) = k exactly for k = 1..=22.
    check(0x3FF0_0000_0000_0000, 0x0000_0000_0000_0000);
    let mut p: u128 = 1;
    for k in 0..=22_u32 {
        #[allow(
            clippy::cast_precision_loss,
            reason = "10^k has at most 52 significant bits here"
        )]
        let x = p as f64;
        check(x.to_bits(), f64::from(k).to_bits());
        p *= 10;
    }
}

#[test]
fn log10_seams_match_the_oracle() {
    // Several doubles around 1, 10, and 10^22 (where the neighbors' results
    // are not the integer), the subnormal boundary and the smallest
    // subnormals, MAX, the halving point near the square root of 2, and
    // both ends of the near-1 region.
    for (x, want) in [
        (0x3FF0_0000_0000_0000, 0x0000_0000_0000_0000),
        (0x3FF0_0000_0000_0001, 0x3C9B_CB7B_1526_E50D),
        (0x3FEF_FFFF_FFFF_FFFF, 0xBC8B_CB7B_1526_E50F),
        (0x3FF0_0000_0000_0002, 0x3CAB_CB7B_1526_E50C),
        (0x3FEF_FFFF_FFFF_FFFE, 0xBC9B_CB7B_1526_E50F),
        (0x3FF0_0000_0000_0003, 0x3CB4_D89C_4FDD_2BC9),
        (0x3FEF_FFFF_FFFF_FFFD, 0xBCA4_D89C_4FDD_2BCC),
        (0x4024_0000_0000_0000, 0x3FF0_0000_0000_0000),
        (0x4024_0000_0000_0001, 0x3FF0_0000_0000_0000),
        (0x4023_FFFF_FFFF_FFFF, 0x3FEF_FFFF_FFFF_FFFF),
        (0x4024_0000_0000_0002, 0x3FF0_0000_0000_0001),
        (0x4023_FFFF_FFFF_FFFE, 0x3FEF_FFFF_FFFF_FFFF),
        (0x4024_0000_0000_0003, 0x3FF0_0000_0000_0001),
        (0x4023_FFFF_FFFF_FFFD, 0x3FEF_FFFF_FFFF_FFFE),
        (0x4480_F0CF_064D_D592, 0x4036_0000_0000_0000),
        (0x4480_F0CF_064D_D593, 0x4036_0000_0000_0000),
        (0x4480_F0CF_064D_D591, 0x4036_0000_0000_0000),
        (0x4480_F0CF_064D_D594, 0x4036_0000_0000_0000),
        (0x4480_F0CF_064D_D590, 0x4036_0000_0000_0000),
        (0x4480_F0CF_064D_D595, 0x4036_0000_0000_0000),
        (0x4480_F0CF_064D_D58F, 0x4036_0000_0000_0000),
        (0x0010_0000_0000_0000, 0xC073_3A71_46F7_2A42),
        (0x0010_0000_0000_0001, 0xC073_3A71_46F7_2A42),
        (0x000F_FFFF_FFFF_FFFF, 0xC073_3A71_46F7_2A42),
        (0x0010_0000_0000_0002, 0xC073_3A71_46F7_2A42),
        (0x000F_FFFF_FFFF_FFFE, 0xC073_3A71_46F7_2A42),
        (0x0010_0000_0000_0003, 0xC073_3A71_46F7_2A42),
        (0x000F_FFFF_FFFF_FFFD, 0xC073_3A71_46F7_2A42),
        (0x0000_0000_0000_0001, 0xC074_34E6_420F_4374),
        (0x0000_0000_0000_0002, 0xC074_3015_3D3B_1B95),
        (0x0000_0000_0000_0003, 0xC074_2D43_F829_AF7E),
        (0x0000_0000_0000_0004, 0xC074_2B44_3866_F3B7),
        (0x7FEF_FFFF_FFFF_FFFF, 0x4073_4413_509F_79FF),
        (0x7FEF_FFFF_FFFF_FFFE, 0x4073_4413_509F_79FF),
        (0x7FEF_FFFF_FFFF_FFFD, 0x4073_4413_509F_79FF),
        (0x7FEF_FFFF_FFFF_FFFC, 0x4073_4413_509F_79FF),
        (0x3FF6_A09E_667F_3BCD, 0x3FC3_4413_509F_7A00),
        (0x3FF6_A09E_667F_3BCE, 0x3FC3_4413_509F_7A02),
        (0x3FF6_A09E_667F_3BCC, 0x3FC3_4413_509F_79FE),
        (0x3FF6_A09E_667F_3BCF, 0x3FC3_4413_509F_7A05),
        (0x3FF6_A09E_667F_3BCB, 0x3FC3_4413_509F_79FB),
        (0x3FF6_A09E_667F_3BD0, 0x3FC3_4413_509F_7A07),
        (0x3FF6_A09E_667F_3BCA, 0x3FC3_4413_509F_79F9),
        (0x3FEF_E000_0000_0000, 0xBF5B_D96A_1D7D_9CBC),
        (0x3FEF_E000_0000_0001, 0xBF5B_D96A_1D7D_9BDD),
        (0x3FEF_DFFF_FFFF_FFFF, 0xBF5B_D96A_1D7D_9D9B),
        (0x3FEF_E000_0000_0002, 0xBF5B_D96A_1D7D_9AFE),
        (0x3FEF_DFFF_FFFF_FFFE, 0xBF5B_D96A_1D7D_9E7B),
        (0x3FEF_E000_0000_0003, 0xBF5B_D96A_1D7D_9A1E),
        (0x3FEF_DFFF_FFFF_FFFD, 0xBF5B_D96A_1D7D_9F5A),
        (0x3FF0_2000_0000_0000, 0x3F6B_AFD4_7221_ED26),
        (0x3FF0_2000_0000_0001, 0x3F6B_AFD4_7221_EE03),
        (0x3FF0_1FFF_FFFF_FFFF, 0x3F6B_AFD4_7221_EC4A),
        (0x3FF0_2000_0000_0002, 0x3F6B_AFD4_7221_EEE0),
        (0x3FF0_1FFF_FFFF_FFFE, 0x3F6B_AFD4_7221_EB6D),
        (0x3FF0_2000_0000_0003, 0x3F6B_AFD4_7221_EFBC),
        (0x3FF0_1FFF_FFFF_FFFD, 0x3F6B_AFD4_7221_EA90),
    ] {
        check(x, want);
    }
}

#[test]
fn log10_handbook_worst_cases() {
    // Every log10 row of Table 12.12 (p. 453), the worst cases over every
    // positive double; the deepest run, 68 bits, is the 0x5ACE... case.
    for (x, want) in [
        (0x1023_6511_6686_B078, 0xC06C_C68A_4AEE_240D),
        (0x1058_3E55_C028_5C96, 0xC06C_A68A_4AEE_240D),
        (0x18EA_8639_E89F_5E46, 0xC067_7D93_3C1A_88E1),
        (0x3CEE_D8C8_7C3B_F5CF, 0xC02C_EE46_3993_92D6),
        (0x3FD2_7D83_8F22_D0A0, 0xBFE1_416C_72A5_88A6),
        (0x3FEB_0CF7_36F1_AE1D, 0xBFB2_AE50_57CD_8C44),
        (0x3FF8_9825_F74A_A6B7, 0x3FC7_E646_F3FA_B0D1),
        (0x4007_1CE4_72EB_84C8, 0x3FDD_7D27_1AB4_EEB4),
        (0x403C_E41D_8FA6_65FA, 0x3FF7_5F49_C6AD_3BAD),
        (0x5ACE_12D6_6744_FF81, 0x4060_2D4F_5372_9E45),
    ] {
        check(x, want);
    }
}

#[test]
fn log10_hard_cases_from_the_published_data() {
    // A fixed selection of the CORE-MATH log10.wc list (commit 48b66d27),
    // spread over the file, subnormal inputs included.
    for (x, want) in [
        (0x0000_449F_B5C8_A96E, 0xC073_56DB_4D19_CAB0),
        (0x10F9_AE84_203B_A5F7, 0xC06C_4568_E19C_CEA3),
        (0x2050_F506_646B_834D, 0xC063_0978_62A2_636A),
        (0x2FFF_2831_2104_191A, 0xC053_318D_3388_367C),
        (0x473F_F818_78E3_DD20, 0x4041_9C2B_EAC5_06D1),
        (0x505E_61A3_8032_AA24, 0x4053_C97E_8312_0235),
        (0x600F_0623_18FC_CF35, 0x4063_56E9_2FDD_DAB5),
        (0x3FF0_8000_0000_001B, 0x3F8B_5E90_8EB1_3D40),
    ] {
        check(x, want);
    }
}
