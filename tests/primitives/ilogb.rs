// tests/primitives/ilogb.rs

//! `ilogb`: the exponent as an integer, with fixed sentinel values.

use elementa::f64::ilogb;

#[test]
fn zero_gives_the_minimum_sentinel() {
    assert_eq!(ilogb(0.0), i32::MIN);
    assert_eq!(ilogb(-0.0), i32::MIN);
}

#[test]
fn nan_gives_the_minimum_sentinel() {
    assert_eq!(ilogb(f64::from_bits(0x7FF8_0000_0000_BEEF)), i32::MIN);
}

#[test]
fn infinity_gives_the_maximum_sentinel() {
    assert_eq!(ilogb(f64::INFINITY), i32::MAX);
    assert_eq!(ilogb(f64::NEG_INFINITY), i32::MAX);
}

#[test]
fn finite_exponents_match_the_binade() {
    assert_eq!(ilogb(1.0), 0);
    assert_eq!(ilogb(-1.999_999), 0);
    assert_eq!(ilogb(2.0), 1);
    assert_eq!(ilogb(0.5), -1);
    assert_eq!(ilogb(f64::MAX), 1023);
}

#[test]
fn subnormal_exponents_reach_minus_1074() {
    assert_eq!(ilogb(f64::from_bits(0x0000_0000_0000_0001)), -1074);
    assert_eq!(ilogb(f64::from_bits(0x000F_FFFF_FFFF_FFFF)), -1023);
    assert_eq!(ilogb(f64::from_bits(0x0010_0000_0000_0000)), -1022);
}
