// src/transcendental/hyperbolic/sinh.rs

//! The hyperbolic sine `sinh(x) = (eˣ − e⁻ˣ)/2`, correctly rounded over the
//! whole domain, and the exponential pair it shares with `cosh`.
//!
//! # Method (Ziv's two steps)
//!
//! **The exponential pair.** For a ≥ 0 write a = (k/128)·ln 2 + r exactly as
//! `exp` does: k = roundeven(a·128/ln 2), |r| ≤ (ln 2)/256, so
//! eᵃ = 2ᵐ·2^(j/128)·eʳ with k = 128m + j. The opposite argument needs no
//! second reduction. `roundeven` is odd (roundeven(−y) = −roundeven(y),
//! since ties go to the even integer either way) and IEEE negation is exact,
//! so k(−a) = −k(a); every operation in `reduced_arg` (products, `two_sum`,
//! `two_product`, subtractions) commutes with negation under
//! round-to-nearest, so r(−a) = −r(a) bit for bit. Hence
//! e⁻ᵃ = 2^m′·2^(j′/128)·e^(−r) with −k = 128m′ + j′: the same r, negated,
//! and the table entry j′ = (−k) mod 128. The self-checks confirm both
//! identities at every table boundary.
//!
//! The definitions sinh a = (eᵃ − e⁻ᵃ)/2 and cosh a = (eᵃ + e⁻ᵃ)/2 are
//! IEEE 754-2019 Table 9.1 (continued), p. 60.
//!
//! **Fast path.** For |x| < `SINH_SMALL` = 2⁻⁴ the odd series
//! x + x³/6 + x⁵·(1/5! + x²/7! + x⁴/9! + x⁶/11!), with the first two terms in
//! double-double, keeps relative precision near 0. (The pair's *bound*, times
//! the cancellation factor coth|x|, would exceed ε below about 2⁻⁸; its actual
//! error is far smaller, because the double-double series errs by about
//! 2⁻¹⁰⁴ absolute. So the small branch is what the proof needs near 0, not
//! what the results need.) Above it, the pair: the
//! mantissas A = 2^(j/128)·eʳ and B = 2^(j′/128)·e^(−r) from `exp`'s series and
//! table, then A − 2^(m′−m)·B in double-double; the result is that times
//! 2^(m−1). From `X_DROP` (≈ 38.12) up, e⁻²ᵃ ≤ 2⁻¹¹⁰ and B is omitted. The
//! scaling by 2^(m−1), not 2ᵐ, is what keeps the window
//! 709.78 < |x| ≤ `X_OVF_H` finite: the mantissa is below 2, and for
//! m − 1 = 1024 the product is formed as (mantissa·2)·2¹⁰²³, each step exact
//! while the result is finite. Ziv's test runs on the mantissa (at least
//! about 1/8, so normal), and the scaling is exact for these normal
//! results. ε = 2⁻⁶³.
//!
//! **Accurate path.** For |x| < `SINH_ACC_SMALL` = 1, the odd Taylor series
//! Σ x^(2i+1)/(2i+1)! to x⁴³ in the 192-bit number ([`Wide`]): no
//! cancellation, and full relative precision for tiny x. From 1 up,
//! e^|x| and e^−|x| from `exp`'s 192-bit kernel, then their half-difference;
//! the cancellation factor there is at most coth 1 < 4/3. The result is
//! within 2⁻¹⁶⁷ and is rounded once.
//!
//! # Correct rounding
//!
//! An accepted fast result is correctly rounded: the bound is rigorous and the
//! test exact. The accurate path is within 2⁻¹⁶⁷ relative. CORE-MATH's
//! `sinh.wc` (commit `fd1314b1`, lines 2241–2247) lists every input with at
//! least 43 identical bits after the rounding bit for 2⁻²⁷ ≤ |x| <
//! 0x1.633ce8fb9f88p+9, from a `BaCSeL` search (`-m 44`); the largest run
//! there is 72, which needs 2^−(54 + 72 + 1), inside the target. Lefèvre and
//! Muller's Table 16 (2003, p. 23) is an independent second source on [2⁻²⁵,
//! overflow) and agrees. The rest:
//!
//! - **|x| < `X_TINY_S` rounds to x.** For 0 < x < 2⁻²⁰,
//!   x < sinh x < x + x³/6 + x⁵/100, so the result lies above x, inside x's
//!   binade or at the next double up; no binade edge below x is involved. It
//!   rounds to x while x³/6 + x⁵/100 is below half an ulp of x, which in the
//!   binade [2⁻²⁶, 2⁻²⁵) holds up to about ∛3·2⁻²⁶ and with room in every
//!   lower binade (x³ shrinks eight times as fast as the ulp). No tie is
//!   possible: sinh x is irrational at every nonzero double. `X_TINY_S` is
//!   the generator's exact first double that does not round to itself:
//!   0x1.7137449123ef7p−26, which rounds up to the next double. `sinh.wc`'s
//!   note says x ≤ that value rounds to x; the 400-bit evaluation and an
//!   independent interval evaluation both put the boundary one double lower,
//!   and the seam tests check the 32 doubles on each side. Negative x
//!   follows by oddness.
//! - **Overflow.** sinh is increasing; `X_OVF_H` is the largest double whose
//!   sinh is below 2¹⁰²⁴·(1 − 2⁻⁵⁴), the round-to-nearest overflow boundary
//!   (IEEE 754-2019 §4.3.1). Above it the result is ±∞.
//!
//! The bounds are sums of named terms in the "Error budgets" section below,
//! each checked at compile time. The polynomial terms are the machine-checked
//! claims `sinh_small` (`SINH_FAST_POLY_BOUND`) and `sinh_accurate`
//! (`SINH_ACCURATE_POLY_BOUND`), proven by the bound checker's series route
//! (0 subintervals). Every power in its error majorant is at least 1 (the
//! constant and linear coefficients are exact), so a claim C over |x| ≤ R
//! gives |E(x)| ≤ C·|x|/R, and |sinh x| ≥ |x| turns that into C/R relative.
//!
//! # Special values
//!
//! `sinh(NaN)` is the canonical NaN; `sinh(±0) = ±0`; `sinh(±∞) = ±∞`;
//! above `X_OVF_H` in magnitude, ±∞; for |x| < `X_TINY_S`, exactly x.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::cast_possible_wrap,
    reason = "every cast is in the reduction's integer bookkeeping: for \
              |x| ≤ X_OVF_H, |k| ≤ 131200 < 2^18, j and j′ are in 0..128, \
              m and m′ are within ±1026, and m′ − m is at least −112 below \
              X_DROP; each bound is in the rustdoc"
)]

use super::hyperbolic_tables as t;
use crate::arith::dd::Dd;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{
    ACCURATE_TARGET, EXP_ACCURATE_TOTAL, EXP_FAST_POLY_REL, EXP_FAST_REDUCTION, EXP_FAST_TABLE,
    EXP_FAST_TOTAL, SUM_SLACK, exp_wide, neg_pow2, pow2, reduce_k, reduced_arg,
};
use crate::transcendental::exponential::exp_tables as et;

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms, each derived in its doc comment. The
// polynomial terms are the machine-checked claims in `hyperbolic_tables.rs`
// and `exp_tables.rs`. Every stated total has a named compile-time check
// (named rather than `const _`, so Rust 1.88's dead-code pass sees the terms
// used).

/// The fast path's stated relative bound, the ε both functions' rounding
/// tests use. Shared with `cosh`.
pub(in crate::transcendental) const HYP_FAST_REL: f64 = neg_pow2(63);

/// A bound on the cancellation factor coth a = (eᵃ + e⁻ᵃ)/(eᵃ − e⁻ᵃ) for
/// a ≥ 2⁻⁴: coth is decreasing, and coth t < 1/t + t/3 for t > 0 (its
/// Laurent series 1/t + t/3 − t³/45 + ⋯ alternates with decreasing terms
/// there), so coth a ≤ 16 + 1/48 < 16.03125.
const COTH_SMALL: f64 = 16.031_25;

/// The same factor for a ≥ 1: coth 1 < 1 + 1/3.
const COTH_ONE: f64 = 4.0 / 3.0;

/// The pair's series, evaluated once as even and odd parts (see
/// [`exp_pair_series`]): the f64 tails c₃ + c₅z and rₕ·(c₄ + c₆z), z = rₕ²,
/// take five roundings of values below 0.17 (at most 0.85u = 2⁻⁵³·², u =
/// 2⁻⁵³) and drop r's low part, as `exp`'s single tail does, and they
/// multiply r³ (at most 2⁻²⁵·⁶), so each series is off by under 2⁻⁷⁸·⁷
/// absolute from these, under 2⁻⁷⁸ relative.
const PAIR_SERIES_TAIL: f64 = neg_pow2(78);

/// The two terms r³·(c₃ + c₅z) and r³·rₕ·(c₄ + c₆z), formed in doubles:
/// as `exp`'s r³·tail (`EXP_FAST_CUBE`), rₕ²'s head times rₕ is r³ within
/// (2 + 9u)·u relative and each product rounds once, so each term is off by
/// at most 4.01u of itself. The odd term is below 2⁻²⁵·⁵⁸·0.1672 <
/// 2⁻²⁸·¹⁶ and the even one below 2⁻³⁶, so together they err by under
/// 2⁻⁷⁹·¹⁴ absolute, under 2⁻⁷⁹ relative to a result of at least
/// e^(−R) ≥ 1 − 2⁻⁸·⁵ (each mantissa of the pair takes both).
const PAIR_SERIES_CUBE: f64 = neg_pow2(79);

/// The double-double operations of the pair's series and table product.
/// Four additions: 1 + r²/2 errs by at most 4u²·(1 + 2⁻¹⁷); adding the
/// double r³·rₕ·(c₄ + c₆z) by at most 2u²·(1 + 2⁻¹⁷); adding the double
/// r³·(c₃ + c₅z) to r by at most 2u²·2⁻⁸ (both terms below 2⁻⁸·⁵); E ± O by
/// at most 4u²·(1 + 2⁻⁸), all against a result of at least 1 − 2⁻⁸. The
/// product r² errs by at most 7u² of a term below 2⁻¹⁷ of the result, and
/// the table product by 7u². With u = 2⁻⁵³ the total is under 18u², stated
/// as the 20u² < 2⁻¹⁰¹·⁶ the earlier form needed, the same as `exp`'s.
const PAIR_SERIES_DD: f64 = neg_pow2(101);

/// Each mantissa of the pair, A = 2^(j/128)·eʳ and B = 2^(j′/128)·e^(−r),
/// relative: the polynomial's truncation (the same degree-6 polynomial,
/// whose claim covers |r| ≤ R for either sign), the tails, the cube terms, the
/// double-double operations, the table entry, and the reduction. Shared
/// with `cosh`.
pub(in crate::transcendental) const PAIR_MANT_TOTAL: f64 = EXP_FAST_POLY_REL
    + PAIR_SERIES_TAIL
    + PAIR_SERIES_CUBE
    + PAIR_SERIES_DD
    + EXP_FAST_TABLE
    + EXP_FAST_REDUCTION;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const PAIR_MANT_WITHIN_EXP: () = assert!(PAIR_MANT_TOTAL <= EXP_FAST_TOTAL * SUM_SLACK);

/// Each mantissa of the pair carries at most `PAIR_MANT_TOTAL` relative,
/// which is `exp`'s fast figure with the series terms re-derived for the
/// single even-and-odd evaluation. The double-double
/// subtraction A − 2^(m′−m)·B errs by at most 4u²·(A + B′); scaling B by a
/// power of two is exact (its result is above 2⁻¹¹³, normal). The absolute
/// error is at most (`PAIR_MANT_TOTAL` + 4u²)·(A + B′), and relative to the
/// difference that is multiplied by (A + B′)/(A − B′) = coth |x|, at most
/// `COTH_SMALL` on this branch.
const PAIR_FAST: f64 = (PAIR_MANT_TOTAL + neg_pow2(104)) * COTH_SMALL;

/// From `X_DROP` up, B′ is omitted: relative to A − B′ that errs by
/// B′/(A − B′) = e⁻²ᵃ/(1 − e⁻²ᵃ) ≤ 2⁻¹¹⁰·(1 + 2⁻¹⁰⁹), bounded by 2⁻¹⁰⁹. That
/// branch has no cancellation, so its total is below `PAIR_FAST`'s plus this.
/// Shared with `cosh`.
pub(in crate::transcendental) const PAIR_DROP: f64 = neg_pow2(109);

/// The pair branch's total relative error. Scaling by 2^(m−1) is exact.
const SINH_PAIR_TOTAL: f64 = PAIR_FAST + PAIR_DROP;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const SINH_PAIR_BUDGET_HOLDS: () = assert!(SINH_PAIR_TOTAL * SUM_SLACK <= HYP_FAST_REL);

/// Small branch: the series' truncation relative to sinh x: C·|x|/R against
/// |sinh x| ≥ |x|, so C/R with R = 2⁻⁴.
const SMALL_POLY: f64 = t::SINH_FAST_POLY_BOUND / t::SINH_SMALL;

/// Small branch: the tail 1/5! + x²/7! + x⁴/9! + x⁶/11!, evaluated in doubles
/// from x²'s high part by Horner's rule. Each rounding errs by at most
/// u = 2⁻⁵³ of its value and reaches the tail scaled by the power of z = x²
/// it is later multiplied by: only the outermost addition, of a value below
/// 0.0084, reaches it unscaled; the other five are scaled by at least
/// z ≤ 2⁻⁸. So the evaluation errs by under 0.0084u·(1 + 5·2⁻⁸) < 2⁻⁵⁹·⁸
/// absolute; dropping x²'s low part (at most u·x²) moves the tail by under its
/// derivative 2⁻¹²·³ times that. The tail multiplies x⁵, so relative to
/// sinh x ≥ |x| the term is under x⁴·2⁻⁵⁹·⁷ ≤ 2⁻⁷⁵·⁷.
const SMALL_TAIL: f64 = neg_pow2(75);

/// Small branch: the double-double operations. The two additions err by at
/// most 4u²·(|a| + |b|) ≤ 4u²·1.01·|sinh x| each; the products forming x²,
/// x³, x³/6, and x⁵ err by at most 7u² of terms below 2⁻¹⁰·⁵ of the result,
/// and the tail's `mul_f64` by 3u² of a term below 2⁻¹⁹ of it: under 9u² <
/// 2⁻¹⁰²·⁸, bounded by 2⁻¹⁰⁰.
const SMALL_DD: f64 = neg_pow2(100);

/// Small branch, total relative error.
const SMALL_TOTAL: f64 = SMALL_POLY + SMALL_TAIL + SMALL_DD;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const SMALL_BUDGET_HOLDS: () = assert!(SMALL_TOTAL * SUM_SLACK <= HYP_FAST_REL);

/// Accurate Taylor branch (|x| < 1): the truncation, relative: C/R with
/// R = 1 (as for the small branch).
const ACC_TAYLOR_POLY: f64 = t::SINH_ACCURATE_POLY_BOUND / t::SINH_ACC_SMALL;

/// Accurate Taylor branch: Horner's rule in x² over 21 steps. Each
/// multiplication truncates by at most 2⁻¹⁹¹ of |acc·x²| < 0.18 and each
/// addition by 2⁻¹⁹¹ of |acc| < 1.18, and an error made at any step is later
/// multiplied only by powers of x² ≤ 1: under 21·1.36·2⁻¹⁹¹ < 2⁻¹⁸⁶·ⁱ⁸ on
/// acc ≥ 1. x²'s own truncation (2⁻¹⁹¹ relative) moves acc by under
/// 2⁻¹⁹¹·x²·acc′(x²) < 2⁻¹⁹³·⁵, and the final product by x adds 2⁻¹⁹¹:
/// under 2⁻¹⁸⁶ in all.
const ACC_TAYLOR_HORNER: f64 = neg_pow2(186);

/// Accurate Taylor branch, total relative error before the one rounding.
const ACC_TAYLOR_TOTAL: f64 = ACC_TAYLOR_POLY + ACC_TAYLOR_HORNER;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ACC_TAYLOR_BUDGET_HOLDS: () = assert!(ACC_TAYLOR_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// Accurate pair branch (|x| ≥ 1): each exponential carries at most
/// `EXP_ACCURATE_TOTAL` relative (`exp`'s accurate budget; its reduction term
/// assumes |k|·(ln 2/128)_hi < 746, and here it is at most |x| + R < 711),
/// so the difference carries that times coth |x| ≤ 4/3; the subtraction
/// truncates by at most 2⁻¹⁹¹ of its result, and halving is exact.
const ACC_PAIR_TOTAL: f64 = EXP_ACCURATE_TOTAL * COTH_ONE + neg_pow2(191);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ACC_PAIR_BUDGET_HOLDS: () = assert!(ACC_PAIR_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for `sinh`: its largest run on the completeness
/// domain is 72, which needs 2^−(54 + 72 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const SINH_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 72 + 1));

// ===========================================================================
// The function
// ===========================================================================

/// The hyperbolic sine.
#[must_use]
pub const fn sinh(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if abs < t::X_TINY_S.to_bits() {
        return x; // |x| < X_TINY_S: sinh x rounds to x (keeps ±0)
    }
    let ax = f64::from_bits(abs);
    let r = if ax > t::X_OVF_H {
        f64::INFINITY // ±∞ and every |x| past the overflow boundary
    } else if let Some(r) = sinh_fast(ax) {
        r
    } else {
        sinh_wide(ax).to_f64()
    };
    if bits >> 63 == 1 { -r } else { r } // odd: negation is exact
}

/// The fast path for a = |x| in [`X_TINY_S`, `X_OVF_H`].
#[inline]
const fn sinh_fast(a: f64) -> Option<f64> {
    if a < t::SINH_SMALL {
        return round_dd(sinh_series_dd(a), HYP_FAST_REL);
    }
    let (mant, m) = exp_pair_dd(a, true);
    match round_dd(mant, HYP_FAST_REL) {
        Some(d) => Some(scale_half(d, m)),
        None => None,
    }
}

/// The odd series x + x³/6 + x⁵·(1/5! + x²/7! + x⁴/9! + x⁶/11!) for |x| < 2⁻⁴,
/// the polynomial of the machine-checked claim `SINH_FAST_POLY_BOUND`.
#[inline]
const fn sinh_series_dd(a: f64) -> Dd {
    let x = Dd::from_f64(a);
    let x2 = x.mul(x);
    let z = x2.hi;
    let c = &t::SINH_FAST_TAIL;
    let tail = c[0] + z * (c[1] + z * (c[2] + z * c[3]));
    let x3 = x2.mul(x);
    let x5 = x3.mul(x2);
    let sixth = Dd {
        hi: t::SIXTH_HI,
        lo: t::SIXTH_LO,
    };
    x.add(x3.mul(sixth)).add(x5.mul_f64(tail))
}

/// eʳ and e⁻ʳ for the reduced |r| ≤ (ln 2)/256, as double-doubles, from
/// one evaluation of `exp`'s degree-6 series P(r) = 1 + r + r²/2 + r³·(c₃ +
/// c₄r + c₅r² + c₆r³), split into its even part E = 1 + r²/2 + r⁴·(c₄ + c₆r²)
/// and odd part O = r + r³·(c₃ + c₅r²), so that P(r) = E + O and
/// P(−r) = E − O as polynomials. The polynomial is the one the
/// machine-checked claim `EXP_FAST_POLY_BOUND` is proven for, over the
/// symmetric range, so the truncation term is unchanged; the evaluation
/// terms are `PAIR_SERIES_TAIL` and `PAIR_SERIES_DD`.
#[inline]
const fn exp_pair_series(r: Dd) -> (Dd, Dd) {
    let rh = r.hi;
    let z = rh * rh;
    let c = &et::EXP_FAST;
    let odd_tail = c[0] + z * c[2];
    let even_tail = rh * (c[1] + z * c[3]);
    let r2 = r.mul(r);
    // r³ times either tail is below 2⁻²⁸ of the result, so both terms are
    // formed in plain doubles from the heads (`PAIR_SERIES_CUBE`).
    let r3h = r2.hi * rh;
    let even = Dd::from_f64(1.0)
        .add(r2.scale(0.5))
        .add_f64(r3h * even_tail);
    let odd = r.add_f64(r3h * odd_tail);
    let neg_odd = Dd {
        hi: -odd.hi,
        lo: -odd.lo,
    };
    (even.add(odd), even.add(neg_odd))
}

/// The exponential pair for a ≥ 0 in the fast path: (M, m) with
/// M = 2^(j/128)·eʳ ∓ 2^(m′−m)·2^(j′/128)·e^(−r) (minus for `sinh`, plus for
/// `cosh`) as a double-double, so that eᵃ ∓ e⁻ᵃ = 2ᵐ·M (see the module doc).
/// From `X_DROP` up the second term is omitted.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "a, k, j, m, r: the reduction's published notation"
)]
pub(in crate::transcendental) const fn exp_pair_dd(a: f64, minus: bool) -> (Dd, i32) {
    let k = reduce_k(a);
    let kf = k as f64;
    let j = (k & 127) as usize;
    let m = ((k - j as i64) / 128) as i32;
    let r = reduced_arg(a, kf);
    let (pos, neg) = exp_pair_series(r);
    let (th, tl) = et::EXP2_J_DD[j];
    let big = Dd { hi: th, lo: tl }.mul(pos);
    if a >= t::X_DROP {
        return (big, m);
    }
    // −k = 128·m′ + j′, with the same r negated (k(−a) = −k(a) exactly), so
    // e^(−r) is the series' other half.
    let kn = -k;
    let jn = (kn & 127) as usize;
    let mn = ((kn - jn as i64) / 128) as i32;
    let (nh, nl) = et::EXP2_J_DD[jn];
    let small = Dd { hi: nh, lo: nl }.mul(neg).scale(pow2(mn - m)); // exact: a power of two, result above 2^-113
    let small = if minus {
        Dd {
            hi: -small.hi,
            lo: -small.lo,
        }
    } else {
        small
    };
    (big.add(small), m)
}

/// d·2^(m−1), exact for the finite normal results the fast paths return.
/// For m − 1 = 1024 the factor isn't a double, so the product is formed as
/// (d·2)·2¹⁰²³: d < 2, so d·2 is exact, and the second step is exact while
/// the result is finite, which `X_OVF_H` guarantees.
#[inline]
pub(in crate::transcendental) const fn scale_half(d: f64, m: i32) -> f64 {
    if m - 1 > 1023 {
        d * 2.0 * pow2(m - 2)
    } else {
        d * pow2(m - 1)
    }
}

/// sinh a for a = |x| ≥ `X_TINY_S` in the 192-bit number, before the final
/// rounding, within 2⁻¹⁶⁷ relative.
#[inline]
pub(in crate::transcendental) const fn sinh_wide(a: f64) -> Wide {
    if a < t::SINH_ACC_SMALL {
        // Σ_{i=0}^{21} x^(2i+1)/(2i+1)! by Horner's rule in x², then times x
        // (the polynomial of `SINH_ACCURATE_POLY_BOUND`).
        let x = Wide::from_f64(a);
        let x2 = x.mul(x);
        let mut acc = t::SINH_WIDE[21];
        let mut i = 21;
        while i > 0 {
            i -= 1;
            acc = acc.mul(x2).add(t::SINH_WIDE[i]);
        }
        return acc.mul(x);
    }
    let mut d = exp_wide(a).sub(exp_wide(-a));
    d.exp -= 1; // halving is exact
    d
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{sinh_fast, sinh_wide};
    use crate::arith::wide::Wide;
    use crate::transcendental::exponential::exp::{reduce_k, reduced_arg};
    use crate::transcendental::hyperbolic::cosh::cosh_wide;
    use crate::transcendental::hyperbolic::hyperbolic_tables as t;

    /// 2^k as a double, for |k| ≤ 1022.
    fn pow2(k: i32) -> f64 {
        f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
    }

    /// The reduction's oddness, which lets one reduction serve eᵃ and e⁻ᵃ:
    /// at the doubles next to every rounding boundary of k (the half-integer
    /// multiples of ln 2/128, every one up to 2048 and every 37th to 131200),
    /// k(−a) = −k(a), the reduced argument of −a is exactly −r(a) (up to the
    /// sign of a zero low part), and −k splits as 128·m′ + j′ with j′ in
    /// 0..128.
    #[test]
    fn hyp_reduction_is_odd_at_every_table_boundary() {
        let step = core::f64::consts::LN_2 / 128.0;
        let mut n = 0;
        let mut k = 0_i64;
        while k < 131_200 {
            #[allow(clippy::cast_precision_loss, reason = "k < 2^18")]
            let mid = (k as f64 + 0.5) * step;
            let b = mid.to_bits();
            for a in [f64::from_bits(b - 1), mid, f64::from_bits(b + 1)] {
                let kp = reduce_k(a);
                assert_eq!(reduce_k(-a), -kp, "k(−a) at {a:e}");
                #[allow(clippy::cast_precision_loss, reason = "|k| < 2^18")]
                let kf = kp as f64;
                let rp = reduced_arg(a, kf);
                let rn = reduced_arg(-a, -kf);
                // Bit for bit, apart from the sign of a zero part (x + 0 maps
                // −0 to +0): the kernel negates r itself, so only values matter.
                assert_eq!(
                    (rn.hi + 0.0).to_bits(),
                    (-rp.hi + 0.0).to_bits(),
                    "r(−a).hi at {a:e}"
                );
                assert_eq!(
                    (rn.lo + 0.0).to_bits(),
                    (-rp.lo + 0.0).to_bits(),
                    "r(−a).lo at {a:e}"
                );
                let kn = -kp;
                let jn = kn & 127;
                assert!((0..128).contains(&jn));
                assert_eq!((kn - jn) % 128, 0, "−k = 128m′ + j′ at {a:e}");
                n += 1;
            }
            k += if k < 2048 { 1 } else { 37 };
        }
        assert!(n > 15_000, "boundaries enumerated: {n}");
    }

    /// The published worst cases (Lefèvre–Muller 2003, Table 16, p. 23; its
    /// run-72 case is also the hardest of `sinh.wc`), x = 1, and `X_OVF_H`,
    /// evaluated **through the accurate path alone**, on both of its branches.
    #[test]
    fn sinh_accurate_path_alone_decides_the_worst_cases() {
        for &(x, want) in &SINH_HARD {
            let got = sinh_wide(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "accurate sinh at {x:#018X}");
        }
    }

    /// The accurate kernels against sinh 2a = 2·sinh a·cosh a. The large
    /// inputs are chosen so that k(2a) = 2k(a) ± 1 (checked here), where a
    /// short reduction constant's error doesn't cancel; the inputs below 1
    /// put a on the Taylor branch and 2a on the pair (or both on Taylor), so
    /// a short series shows: at a = 0.9, dropping the last two terms leaves
    /// about 2⁻¹⁷² relative, far above the 2⁻¹⁷⁸ asked here. The input
    /// 3·2⁻³² checks that the Taylor branch, not the pair, serves tiny
    /// arguments (the pair there would cancel some 30 bits).
    #[test]
    fn sinh_accurate_kernels_meet_the_doubling_identity() {
        let step = core::f64::consts::LN_2 / 128.0;
        let mut inputs = [0.0_f64; 8];
        for (slot, k) in inputs.iter_mut().zip([55_400_i64, 1_234, 300]) {
            #[allow(clippy::cast_precision_loss, reason = "k < 2^17")]
            let a = (k as f64 + 0.4) * step;
            let k1 = reduce_k(a);
            let k2 = reduce_k(2.0 * a);
            assert!(
                k2 == 2 * k1 + 1 || k2 == 2 * k1 - 1,
                "k₂ = 2k₁ ± 1 at {a:e}"
            );
            *slot = a;
        }
        inputs[3] = 0.9;
        inputs[4] = 0.6;
        inputs[5] = 0.3;
        inputs[6] = 3.0 * pow2(-32);
        inputs[7] = 1.375;
        for a in inputs {
            let lhs = sinh_wide(2.0 * a);
            let mut rhs = sinh_wide(a).mul(cosh_wide(a));
            rhs.exp += 1;
            let d = lhs.sub(rhs).to_f64().abs();
            let v = lhs.to_f64().abs();
            assert!(
                d <= v * pow2(-178),
                "sinh 2a − 2 sinh a cosh a = {d:e} at a = {a:e}"
            );
        }
    }

    /// The accurate Taylor branch keeps relative precision for tiny
    /// arguments: at a = 2⁻³⁹, a⁵/120 ≈ 2⁻²⁰² lies below the 2⁻¹⁹¹ absolute
    /// truncation of any form through eᵃ − e⁻ᵃ, but about 28 bits above the
    /// series' own 2⁻¹⁹¹·a. So (v − a − a³/6)/a⁵ must come out at 1/120 to
    /// far better than the 2⁻²⁰ asked here.
    #[test]
    fn sinh_accurate_path_keeps_relative_precision_near_zero() {
        for a in [pow2(-39), 1.5 * pow2(-40)] {
            let v = sinh_wide(a);
            let x = Wide::from_f64(a);
            let cube_over_6 = x.mul(x).mul(x).mul(t::SINH_WIDE[1]); // SINH_WIDE[1] = 1/3!
            let d = v.sub(x).sub(cube_over_6).to_f64();
            let fifth = a * a * a * a * a;
            let ratio = d / fifth;
            let err = (ratio - 1.0 / 120.0).abs();
            assert!(
                err < pow2(-20) / 120.0,
                "sinh_wide({a:e}): quintic coefficient {ratio:e}"
            );
        }
    }

    /// How often the fast path declines on a seeded sample: half log-uniform
    /// over the whole finite range, half uniform on (0, 40). The fraction is
    /// a measured constant of this build; the assert is a loose ceiling that
    /// catches a fast path that has stopped accepting.
    #[test]
    fn sinh_fast_path_fraction_stays_small() {
        let mut state = 0x5EED_0000_0000_0004_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        let mut declined = 0_u32;
        let mut total = 0_u32;
        for i in 0..65_536_u32 {
            let a = if i % 2 == 0 {
                f64::from_bits((970 + next() % 63) << 52 | (next() & 0x000F_FFFF_FFFF_FFFF))
            } else {
                #[allow(
                    clippy::cast_precision_loss,
                    reason = "53 explicit bits survive the shift"
                )]
                let u = (next() >> 11) as f64 * pow2(-53);
                40.0 * u
            };
            if !(t::X_TINY_S..=t::X_OVF_H).contains(&a) {
                continue;
            }
            total += 1;
            if sinh_fast(a).is_none() {
                declined += 1;
            }
        }
        assert!(
            declined * 16 < total,
            "the fast path declined {declined} of {total}"
        );
    }

    /// The hard cases the accurate-path self-check runs: (input, sinh).
    static SINH_HARD: [(u64, u64); 13] = [
        (0x3EBD_FFFF_FFFF_FE3E, 0x3EBE_0000_0000_0FD2), // run 72
        (0x3EDD_FFFF_FFFF_E3E0, 0x3EDE_0000_0000_FD20), // run 60
        (0x3FA1_35E3_1FDD_05D3, 0x3FA1_36B7_8B25_CC57), // run 54
        (0x3FC0_DC68_D5E8_F959, 0x3FC0_E8E7_3DC4_FEE4), // run 54
        (0x3FD6_16CC_75D4_9226, 0x3FD6_87BD_068C_1C1E), // run 55
        (0x3FF3_FFC1_2B81_CBC2, 0x3FF9_A0FF_413A_1AF3), // run 53
        (0x4007_F004_6225_D651, 0x4023_E114_87DA_075D), // run 53
        (0x403C_089F_CF16_6171, 0x4265_C452_E0E3_7569), // run 54
        (0x404E_07E7_1BFC_F06F, 0x4549_1EC4_412C_344F), // run 55
        (0x4065_4CD1_FEA7_663A, 0x4F3C_9081_0D35_4618), // run 55
        (0x407D_6479_EBA7_C971, 0x6A46_2A88_6136_29B6), // run 55
        (0x3FF0_0000_0000_0000, 0x3FF2_CD9F_C44E_B982), // 1: the pair branch's first input
        (0x4086_33CE_8FB9_F87D, 0x7FEF_FFFF_FFFF_FD3B), // X_OVF_H
    ];
}
