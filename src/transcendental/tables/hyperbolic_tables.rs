// src/transcendental/tables/hyperbolic_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: sinh x = (e^x - e^-x)/2, cosh x = (e^x + e^-x)/2 (IEEE 754-2019
// Table 9.1 (continued) p. 60) and the series sinh x = sum x^(2i+1)/(2i+1)!.
// Do not edit by hand.

#![allow(clippy::unreadable_literal, clippy::excessive_precision)]

use crate::transcendental::wide::Wide;

/// For |x| below this, sinh x rounds to x (refined against that predicate at
/// 400 bits; about cbrt(3) 2^-26).
pub(crate) const X_TINY_S: f64 = f64::from_bits(0x3E57137449123EF7);
/// For |x| below this, cosh x rounds to 1 (refined at 400 bits; about 2^-26).
pub(crate) const X_TINY_C: f64 = f64::from_bits(0x3E50000000000000);
/// The largest double whose sinh, and whose cosh, stays below the overflow
/// breakpoint 2^1024 (1 - 2^-54); refined for each function, and they agree.
pub(crate) const X_OVF_H: f64 = f64::from_bits(0x408633CE8FB9F87D);
/// The smallest double with e^(-2x) <= 2^-110: from here up the fast path
/// omits the e^-|x| term (about 38.12).
pub(crate) const X_DROP: f64 = f64::from_bits(0x40430FC1931F09CA);
/// sinh's fast small branch runs for |x| below this, 2^-4.
pub(crate) const SINH_SMALL: f64 = f64::from_bits(0x3FB0000000000000);
/// sinh's accurate Taylor branch runs for |x| below this, 1.
pub(crate) const SINH_ACC_SMALL: f64 = f64::from_bits(0x3FF0000000000000);

/// 1/6 as a double-double, the cubic coefficient of the fast series.
pub(crate) const SIXTH_HI: f64 = f64::from_bits(0x3FC5555555555555);
pub(crate) const SIXTH_LO: f64 = f64::from_bits(0x3C65555555555555);
/// The fast series' tail coefficients 1/5!, 1/7!, 1/9!, 1/11!, as doubles.
pub(crate) static SINH_FAST_TAIL: [f64; 4] = [
    f64::from_bits(0x3F81111111111111),
    f64::from_bits(0x3F2A01A01A01A01A),
    f64::from_bits(0x3EC71DE3A556C734),
    f64::from_bits(0x3E5AE64567F544E4),
];

/// The accurate series' coefficients 1/(2i+1)! for i = 0..=21, at 192 bits.
pub(crate) static SINH_WIDE: [Wide; 22] = [
    Wide {
        sign: false,
        limbs: [0x8000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAB],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0x8888888888888888, 0x8888888888888888, 0x8888888888888889],
        exp: -7,
    },
    Wide {
        sign: false,
        limbs: [0xD00D00D00D00D00D, 0x00D00D00D00D00D0, 0x0D00D00D00D00D01],
        exp: -13,
    },
    Wide {
        sign: false,
        limbs: [0xB8EF1D2AB6399C7D, 0x560E4472800B8EF1, 0xD2AB6399C7D560E4],
        exp: -19,
    },
    Wide {
        sign: false,
        limbs: [0xD7322B3FAA271C7F, 0x3A3F25C1BEE38F10, 0x15B9788DB55562C8],
        exp: -26,
    },
    Wide {
        sign: false,
        limbs: [0xB092309D43684BE5, 0x1C198E91D7B4269D, 0x9BABDFA238E39942],
        exp: -33,
    },
    Wide {
        sign: false,
        limbs: [0xD73F9F399DC0F88E, 0xC32B58774657F48F, 0x5EAF6383ED943C0C],
        exp: -41,
    },
    Wide {
        sign: false,
        limbs: [0xCA963B81856A5359, 0x3028CBBB8D7FF53B, 0xA468D621D08B83CF],
        exp: -49,
    },
    Wide {
        sign: false,
        limbs: [0x97A4DA340A0AB926, 0x50F61DBDCB3A5ABF, 0x5BA0D03143C6BF7C],
        exp: -57,
    },
    Wide {
        sign: false,
        limbs: [0xB8DC77B6E7AB8C5F, 0x78A37E77372290C2, 0x43D03ABFB695A2B9],
        exp: -66,
    },
    Wide {
        sign: false,
        limbs: [0xBB0DA098B1C0CECB, 0xDC3826EBFB13CC26, 0xB7F82329322C272E],
        exp: -75,
    },
    Wide {
        sign: false,
        limbs: [0x9F9E66E8B2FD46A7, 0x22520CBBB7885C49, 0xFFF94A60980A5EE0],
        exp: -84,
    },
    Wide {
        sign: false,
        limbs: [0xE8D58E16E6751905, 0x4D0C78AEA13B9A50, 0x3A4F316A9F0E65ED],
        exp: -94,
    },
    Wide {
        sign: false,
        limbs: [0x92CFCC5A1AC56BD5, 0xF1873BB378948EB3, 0x37AEC824F693CC40],
        exp: -103,
    },
    Wide {
        sign: false,
        limbs: [0xA1A6973C1FADE217, 0x0F7237D35FE1C89D, 0xB1796DB749DB7122],
        exp: -113,
    },
    Wide {
        sign: false,
        limbs: [0x9CC092A6E86A8DA9, 0xC166FFD4BA113EA8, 0x6E092492B439A402],
        exp: -123,
    },
    Wide {
        sign: false,
        limbs: [0x86E2CE38B6C8F941, 0x9E3FAD3F0311D9D7, 0xED1981FFBECBA15A],
        exp: -133,
    },
    Wide {
        sign: false,
        limbs: [0xCF6468E4A742D7A6, 0x3C58AE1EC4E979FE, 0x5954939A2182E419],
        exp: -144,
    },
    Wide {
        sign: false,
        limbs: [0x8F4CA24D25D66F00, 0x8223B575A61D5979, 0x81178BA4E24BEE1A],
        exp: -154,
    },
    Wide {
        sign: false,
        limbs: [0xB2F30E1CE812063F, 0x12E7E8D8D96E5442, 0xD0A9443D0B9C02A0],
        exp: -165,
    },
    Wide {
        sign: false,
        limbs: [0xCAEDA292BF28916E, 0x5D72B6F79B901B83, 0x0CF0B5B5C64A49DA],
        exp: -176,
    },
];

/// The polynomial-bound claims, absolute, each proven by the bound checker
/// in exact rational arithmetic (a series majorant or interval
/// subdivision) and tied to its proof by a test. The budgets are built
/// from these.
/// The `sinh_small` claim: 1/2^82.
pub(crate) const SINH_FAST_POLY_BOUND: f64 = f64::from_bits(0x3AD0000000000000);
/// The `sinh_accurate` claim: 1/2^186.
pub(crate) const SINH_ACCURATE_POLY_BOUND: f64 = f64::from_bits(0x3450000000000000);
