// tests/primitives/scalbn.rs

//! `scalbn`: identical to `ldexp` in every bit; these cases pin the
//! equivalence at the places where rounding happens.

use elementa::f64::{ldexp, scalbn};

#[track_caller]
fn assert_same(x: f64, n: i32) {
    let a = scalbn(x, n).to_bits();
    let b = ldexp(x, n).to_bits();
    assert!(
        a == b,
        "scalbn 0x{a:016x} != ldexp 0x{b:016x} at ({x:?}, {n})"
    );
}

#[test]
fn matches_ldexp_at_the_tie_to_zero() {
    assert_same(1.0, -1075);
    assert_eq!(scalbn(1.0, -1075).to_bits(), 0);
}

#[test]
fn matches_ldexp_at_the_overflow_boundary() {
    assert_same(1.0, 1024);
    assert_eq!(scalbn(1.0, 1024).to_bits(), f64::INFINITY.to_bits());
}

#[test]
fn matches_ldexp_at_the_subnormal_carry() {
    let all_ones = f64::from_bits(0x3FFF_FFFF_FFFF_FFFF);
    assert_same(all_ones, -1023);
    assert_eq!(scalbn(all_ones, -1023).to_bits(), 0x0010_0000_0000_0000);
}

#[test]
fn nan_is_canonicalized_by_scalbn() {
    assert_eq!(
        scalbn(f64::from_bits(0x7FF8_0000_0000_BEEF), 3).to_bits(),
        0x7FF8_0000_0000_0000
    );
}

#[test]
fn matches_ldexp_on_a_spread_of_cases() {
    for x in [
        0.0,
        -0.0,
        1.5,
        -1.5,
        f64::MAX,
        f64::from_bits(1),
        f64::INFINITY,
    ] {
        for n in [
            i32::MIN,
            -1076,
            -1075,
            -1074,
            -53,
            0,
            53,
            1023,
            1024,
            i32::MAX,
        ] {
            assert_same(x, n);
        }
    }
}
