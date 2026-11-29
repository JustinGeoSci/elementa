// tests/transcendental/sincos.rs

//! The shipped tests for `sincos`: special values, and agreement with `sin` and
//! `cos`, bit for bit, on every named case, every seam center, and a seeded
//! sample over the whole range.

use elementa::f64::{cos, sin, sincos};

const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

fn agree(x: f64) {
    let (s, c) = sincos(x);
    assert_eq!(
        (s.to_bits(), c.to_bits()),
        (sin(x).to_bits(), cos(x).to_bits()),
        "sincos({:#018X}) differs from (sin, cos)",
        x.to_bits()
    );
}

#[test]
fn sincos_special_values() {
    for bits in [
        0x7FF8_0000_0000_0000_u64,
        0x7FF8_0000_0000_BEEF,
        0x7FF0_0000_0000_0000,
        0xFFF0_0000_0000_0000,
    ] {
        let (s, c) = sincos(f64::from_bits(bits));
        assert_eq!((s.to_bits(), c.to_bits()), (CANONICAL_NAN, CANONICAL_NAN));
    }
    let (s, c) = sincos(0.0);
    assert_eq!((s.to_bits(), c.to_bits()), (0, 0x3FF0_0000_0000_0000));
    let (s, c) = sincos(-0.0);
    assert_eq!(
        (s.to_bits(), c.to_bits()),
        (0x8000_0000_0000_0000, 0x3FF0_0000_0000_0000)
    );
}

#[test]
fn sincos_matches_sin_and_cos_on_the_named_cases() {
    for bits in [
        0x3EBE_0000_0000_01C2, // sin run 72
        0x3F85_98BA_E9E6_32F6, // sin run 59
        0x3FDF_E767_739D_0F6D, // sin run 65
        0x3FF9_21FB_5444_2D18, // sin run 54
        0x4006_7567_4577_0A51, // sin run 54
        0x3E88_0000_0000_0009, // cos run 88
        0x3E98_0000_0000_0024, // cos run 82
        0x3ED2_0000_0000_0F30, // cos run 60
        0x3F60_6B50_5550_E6B2, // cos run 58
        0x3F99_7CCD_3D2C_438F, // cos run 55
        0x3FF6_B8A6_273D_7C21, // cos run 54
        0x3ECE_0000_0000_0708, // sin run 66
        0x3EDE_0000_0000_1C20, // sin run 60
        0x4003_4EC2_F9FC_9C00, // cos run 58
        0x7DEE_009C_5314_8BE1, // sin run 64
        0x75BC_FE48_2285_F8ED, // sin run 63
        0x7506_AC5B_262C_A1FF, // sin run 68; e = 849
        0x6A7D_B41F_3CB7_1D7B, // sin run 63
        0x6404_C96C_1113_4D36, // sin run 63
        0x4C4E_7E44_A78A_C18C, // sin run 63
        0x4872_3028_0C47_F5C1, // sin run 63
        0x4825_04CA_C51F_1EAF, // sin run 64
        0x416B_951F_1572_EBA5, // sin run 65
        0x7ED5_AFB7_1071_05D9, // cos run 62
        0x7DFE_009C_5314_8BE1, // cos run 62
        0x794B_7FE8_9BF8_6037, // cos run 62
        0x7536_AC5B_262C_A1FF, // cos run 62
        0x7526_AC5B_262C_A1FF, // cos run 64
        0x7516_AC5B_262C_A1FF, // cos run 66
        0x51C1_FA76_7506_79FC, // cos run 62
        0x4835_04CA_C51F_1EAF, // cos run 62
        0x417B_951F_1572_EBA5, // cos run 63
        0x4046_C6CB_C45D_C8DE, // e = 5, below 2^30
        0x3FE0_0000_0000_0000, // 5e-1
        0x3FF0_0000_0000_0000, // 1e0
        0x4000_0000_0000_0000, // 2e0
        0x4024_0000_0000_0000, // 1e1
        0x412E_8480_0000_0000, // 1e6
        0x4480_F0CF_064D_D592, // 1e22
        0x7FEF_FFFF_FFFF_FFFF, // 1.7976931348623157e308
        0x3EFF_7510_4D55_1D69, // 3e-5
        0x01A5_6E1F_C2F8_F359, // 1e-300
        0x0000_0000_0000_0001, // 5e-324
        0x3FE9_21FB_5444_2D18, // 7.853981633974483e-1
        0x3FF9_21FB_5444_2D18, // 1.5707963267948966e0
        0x4009_21FB_5444_2D18, // 3.141592653589793e0
        0x4009_21FC_1444_2D18, // n = 1
        0x4009_220B_5444_2D18, // n = 1
        0x4009_217B_5444_2D18, // n = 1
        0x4019_21FB_B444_2D18, // n = 2
        0x4019_2203_5444_2D18, // n = 2
        0x4019_21BB_5444_2D18, // n = 2
        0x4022_D97C_AF33_21D2, // n = 3
        0x4022_D980_7F33_21D2, // n = 3
        0x4022_D95C_7F33_21D2, // n = 3
        0x4035_FDBC_01BB_A775, // n = 7
        0x4035_FDBD_E9BB_A775, // n = 7
        0x4035_FDAB_E9BB_A775, // n = 7
        0x4073_A28C_5B55_433B, // n = 100
        0x4073_A28C_79D5_433B, // n = 100
        0x4073_A28B_59D5_433B, // n = 100
    ] {
        agree(f64::from_bits(bits));
        agree(-f64::from_bits(bits));
    }
}

#[test]
fn sincos_matches_sin_and_cos_around_every_seam() {
    // The tiny thresholds of both functions, the reduction threshold, the
    // quadrant boundary, the row boundaries, and the decline threshold, each
    // with 32 doubles on either side.
    for center in [
        0x3E57_1374_4912_3EF7_u64,
        0x3E46_A09E_667F_3BCD,
        0x4130_0000_0000_0000,
        0x3FE9_21FB_5444_2D18,
        0x3F80_0000_0000_0000,
        0x3FF9_41FB_5444_2D18,
        0x3FF9_21FC_5444_2D18,
    ] {
        for d in 0..=64_u64 {
            agree(f64::from_bits(center - 32 + d));
        }
    }
}

#[test]
fn sincos_matches_sin_and_cos_on_a_seeded_sample() {
    // Half raw bit patterns (every finite double equally likely by pattern),
    // half uniform on (0, 100).
    let mut state = 0x5EED_0000_0000_5C05_u64;
    for i in 0..20_000_u32 {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        let v = state.wrapping_mul(0x2545_F491_4F6C_DD1D);
        let x = if i % 2 == 0 {
            f64::from_bits(v)
        } else {
            #[allow(
                clippy::cast_precision_loss,
                reason = "53 explicit bits survive the shift"
            )]
            let u = (v >> 11) as f64 / 9_007_199_254_740_992.0;
            100.0 * u
        };
        let (s, c) = sincos(x);
        if x.is_nan() {
            assert_eq!((s.to_bits(), c.to_bits()), (CANONICAL_NAN, CANONICAL_NAN));
        } else {
            agree(x);
        }
    }
}
