// src/transcendental/circular/sincos.rs

//! The sine and cosine, and `sincos`, which returns both: each correctly
//! rounded over the whole double range.
//!
//! # Method (Ziv's two steps)
//!
//! **Reduction.** x = k·(π/2) + r with q = k mod 4 ([`super::reduce`]):
//! Cody–Waite below 2²⁰ and integer Payne–Hanek above on the fast path,
//! Payne–Hanek everywhere on the accurate path. The definitions are IEEE
//! 754-2019 Table 9.1 (continued), p. 60, in radians (the note under the
//! table). sin is odd and cos even, so both are computed from |x| and sin's
//! sign is applied at the end, exactly.
//!
//! **Quadrant.** With q = k mod 4, sin|x| is sin r, cos r, −sin r, −cos r for
//! q = 0, 1, 2, 3, and cos|x| is cos r, −sin r, −cos r, sin r. A result near
//! zero always comes from sin r with small r, never from cos r (at least 0.70
//! on |r| ≤ π/4 + 2⁻³¹).
//!
//! **Fast path.** The kernel works on |r| (sin r takes r's sign). With
//! j = round(64·|rₕ|), 0 ≤ j ≤ 51, and a = j/64, t = (|rₕ| − a) + rₗ as a
//! double-double: |rₕ| − a is exact by Sterbenz's lemma for j ≥ 1 (|rₕ| is
//! within 1/128 of a, and a − 1/128 ≥ a/2), and it is |rₕ| itself for j = 0,
//! so t is exact and |t| ≤ 2⁻⁷ + 2⁻⁵⁴. Then sin t = t + t³·P(t²) and
//! cos t = 1 − t²/2 + t⁴·Q(t²), the Taylor prefixes through t⁹ and t¹⁰, and
//! the angle-addition formulas
//!
//! ```text
//! sin(a + t) = Sⱼ·cos t + Cⱼ·sin t,   cos(a + t) = Cⱼ·cos t − Sⱼ·sin t,
//! ```
//!
//! with Sⱼ = sin(j/64) and Cⱼ = cos(j/64) as double-doubles. For j = 0 the
//! kernel returns sin t and cos t directly (S₀ = 0, C₀ = 1), so results near
//! zero keep their relative precision. The only cancellation is in
//! sin(a + t) for j = 1 and t < 0, where the result stays above sin(1/128) and
//! the cancellation factor is below 3 (`K_S`); cos(a + t) never cancels
//! (Cⱼ ≥ cos(51/64) > 0.69 and |Sⱼ·sin t| < 2⁻⁷). ε = 2⁻⁶³ per output.
//!
//! **Accurate path.** r from the accurate reduction, within 2⁻¹⁸⁹ relative,
//! and the Maclaurin series of sin r through r⁴⁵ and of cos r through r⁴⁴ on
//! |r| ≤ 13/16 in the 192-bit number ([`Wide`]), no table. The selected value
//! is within 2⁻¹⁶⁷ relative and is rounded once.
//!
//! # Correct rounding
//!
//! An accepted fast result is correctly rounded: the bound is rigorous and
//! the test exact ([`round_dd`]). The accurate path is within 2⁻¹⁶⁷
//! relative. CORE-MATH's `sin.wc` (commit `48b66d27`) and `cos.wc` (commit
//! `69f27672`) list every input with at least 43 identical bits after the
//! rounding bit: `sin.wc` (lines 4334–4339 and 41740–41741) over
//! [0x1.7137449123ef6p−26, 2¹¹) and [2¹⁰, 2¹⁰²⁴), from a `BaCSeL` search
//! (`-m 44`) and from the search of Lefèvre, Ly, and Zimmermann (ARITH
//! 2026, §IV, p. 119); `cos.wc` (lines 1600–1601 and 40252–40253) over
//! [2⁻²⁷, 2¹¹) and [2¹⁰, 2¹⁰²⁴), likewise. The largest run in those domains
//! is 88 (`cos`, near 2⁻²³), which needs 2^−(54 + 88 + 1), inside the
//! target. Lefèvre and Muller (2003, Tables 8 and 10, pp. 18–19), the
//! Handbook of Floating-Point Arithmetic (Muller et al., 2010, Table 12.15,
//! p. 456), and the 2026 paper's Tables V and VI (pp. 119–120) are second
//! sources and agree. The rest:
//!
//! - **|x| < `X_TINY_SIN`: sin x rounds to x.** For 0 < x < 2⁻²⁰,
//!   x − x³/6 < sin x < x, so the result lies below x. It rounds to x while
//!   x³/6 is below half the gap below x: in the binade [2⁻²⁶, 2⁻²⁵) that
//!   gap is 2⁻⁷⁸ and the bound holds up to about ∛3·2⁻²⁶ (Lefèvre and Muller
//!   2003, Table 2, p. 9); at x = 2ᵉ the gap below is half as wide, but
//!   x³/6 = 2^(3e)/6 is far below 2^(e−54) there, and in every lower binade
//!   x³ shrinks eight times as fast as the gap. No tie is possible: sin x is
//!   irrational at every nonzero double. `X_TINY_SIN` is the generator's
//!   exact first double whose sine does not round to itself,
//!   0x1.7137449123ef7p−26. Subnormal inputs lie far inside. Negative x by
//!   oddness.
//! - **|x| < `X_TINY_COS`: cos x rounds to 1.** For 0 < x < 2⁻²⁰,
//!   1 − x²/2 < cos x < 1; the gap below 1 is 2⁻⁵³, so cos x rounds to 1
//!   while 1 − cos x < 2⁻⁵⁴, about x below √2·2⁻²⁷ (Table 2, p. 9). No tie
//!   is possible (1 − cos x is irrational). `X_TINY_COS` is the exact first
//!   double whose cosine does not round to 1, 0x1.6a09e667f3bcdp−27.
//! - **No overflow or underflow.** |sin x| and |cos x| are at most 1, and for
//!   any double outside the tiny regimes they are at least about 2⁻⁶¹ (the
//!   reduced argument is never below 2⁻⁶⁰·⁸⁸⁸ in magnitude, Handbook §11.2,
//!   p. 384), so every result is a normal double.
//!
//! The bounds are sums of named terms in the "Error budgets" section below,
//! each checked at compile time. The polynomial terms are the
//! machine-checked claims `sin_fast` (`SIN_FAST_POLY_BOUND`), `cos_fast`
//! (`COS_FAST_POLY_BOUND`), `sin_accurate` (`SIN_ACCURATE_POLY_BOUND`) and
//! `cos_accurate` (`COS_ACCURATE_POLY_BOUND`), proven by the bound checker's
//! series route (0 subintervals). For sine every power in the error
//! majorant is at least 1, so a claim C over |t| ≤ R gives |E(t)| ≤ C·|t|/R.
//!
//! # Special values
//!
//! `sin(NaN)` and `cos(NaN)` are the canonical NaN, as are `sin(±∞)` and
//! `cos(±∞)`; `sin(±0) = ±0` and `cos(±0) = 1`; for |x| < `X_TINY_SIN`,
//! `sin(x)` is exactly x, and for |x| < `X_TINY_COS`, `cos(x)` is exactly 1.
//! `sincos(x)` is `(sin(x), cos(x))` bit for bit on every input.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    reason = "j = round(64·|r|) is in 0..=51 (|r| ≤ π/4 + 2^-31, so 64·|r| < \
              50.3) and indexes the 52-row table; the cast is exact"
)]

use super::reduce::{A_CW, reduce_fast, reduce_wide};
use super::trig_tables as t;
use crate::arith::dd::Dd;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::primitives::round::roundeven;
use crate::transcendental::exponential::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms, each derived in its doc comment. The
// polynomial terms are the machine-checked claims in `trig_tables.rs`. Every
// stated total has a named compile-time check (named rather than `const _`,
// so Rust 1.88's dead-code pass sees the terms used). u = 2⁻⁵³.

/// The fast path's stated relative bound per output, the ε the rounding
/// tests use.
const TRIG_FAST_REL: f64 = neg_pow2(63);

/// The reduction's relative error on r: at most `A_CW` absolute, and either
/// k = 0 (r = x, exact) or |r| ≥ `R_MIN` (the fast path declines below it),
/// so at most `A_CW`/`R_MIN` = 2⁻⁷⁴ relative. sin and cos move by at most
/// that relative: |r·cot r| ≤ 1 and |r·tan r| ≤ 1 on |r| ≤ π/4 + 2⁻³¹.
const TRIG_FAST_REDUCTION: f64 = A_CW / t::R_MIN;

/// sin t's polynomial truncation, as a multiple of |t|: the claim C over
/// |t| ≤ R gives |E(t)| ≤ C·|t|/R (every power in the majorant is at least 1).
const SIN_T_POLY: f64 = t::SIN_FAST_POLY_BOUND / t::FAST_R;

/// sin t's evaluation, as a multiple of |t|. The tail fl(fl(tₕ·z)·P(z)), with
/// z = fl(tₕ²): P by Horner's rule in doubles errs by at most 1.01u of its
/// value (only the outermost addition, of −1/6, reaches it unscaled; the rest
/// are scaled by z ≤ 2⁻¹⁴), z, tₕ·z, and the last product each by u, and
/// using tₕ for t (|tₗ| ≤ u·|tₕ|) by 3u: under 8u of a tail at most
/// |t|·R²/6·(1 + 2⁻¹²), so under 8u·2⁻¹⁴/6·(1 + 2⁻¹²) < 2⁻⁶⁶·⁵ of |t|. The
/// `add_f64` adds 2u²·(|t| + |tail|) < 2⁻¹⁰⁴·⁹ of |t|.
const SIN_T_EVAL: f64 = neg_pow2(66) + neg_pow2(104);

/// sin t's total error, as a multiple of |t|.
const SIN_T_TOTAL: f64 = SIN_T_POLY + SIN_T_EVAL;

/// cos t's polynomial truncation, absolute (the claim C over |t| ≤ R).
const COS_T_POLY: f64 = t::COS_FAST_POLY_BOUND;

/// cos t's evaluation, absolute. The tail fl(fl(z·z)·Q(z)): z = fl(tₕ²) is
/// within 3u of t² (its rounding and tₕ for t), z² within 7u of t⁴, Q by
/// Horner's rule within 1.01u (the outermost addition, of 1/24, dominates),
/// and the product adds u: under 10u of a tail at most R⁴/24·(1 + 2⁻¹²),
/// that is under 10·2⁻⁵³·2⁻²⁸/24·(1 + 2⁻¹²) < 2⁻⁸²·² absolute. The
/// double-double steps: t² (7u² of t² ≤ 2⁻¹⁴), 1 − t²/2 (4u²·(1 + 2⁻¹⁵)) and
/// the `add_f64` (2u²·(1 + 2⁻¹⁵)): under 7u² < 2⁻¹⁰³·¹.
const COS_T_EVAL: f64 = neg_pow2(82) + neg_pow2(103);

/// cos t's total error, absolute, and relative to cos t ≥ 1 − R²/2 > 1 − 2⁻¹⁴
/// (the factor 1 + 2⁻¹³ covers the division).
const COS_T_TOTAL: f64 = (COS_T_POLY + COS_T_EVAL) * (1.0 + neg_pow2(13));

/// The table entries Sⱼ and Cⱼ as double-doubles: hi is the nearest double
/// and lo the nearest to the rest, so each is within 2⁻¹⁰⁶ relative
/// (bounded here by 2⁻¹⁰⁴).
const TRIG_TABLE: f64 = neg_pow2(104);

/// The combination's own double-double operations, relative to the sum of
/// the magnitudes of the two products: each product errs by at most 7u² of
/// itself, and the addition by 4u² of the sum of magnitudes: 11u² < 2⁻¹⁰²·⁵.
const TRIG_COMBINE: f64 = neg_pow2(102);

/// The cancellation factor of sin(a + t) = Sⱼ·cos t + Cⱼ·sin t: the sum of
/// the products' magnitudes over the result. It is largest for j = 1 and
/// t = −(2⁻⁷ + 2⁻⁵⁴), where it is (sin(1/64)·cos t + cos(1/64)·sin|t|)/
/// sin(1/64 − |t|) ≈ 2.99977; for larger j the result grows and the factor
/// falls (about 1.67 at j = 2). Bounded by 3 + 2⁻⁷.
const K_S: f64 = 3.0 + neg_pow2(7);

/// The same factor for cos(a + t) = Cⱼ·cos t − Sⱼ·sin t: at most
/// 1 + 2·Sⱼ·|sin t|/cos(a + t) ≤ 1 + 2·0.72·2⁻⁷/0.70 < 1.017, bounded by
/// 1 + 2⁻⁵ (j = 0 has no combination).
const K_C: f64 = 1.0 + neg_pow2(5);

/// sin(a + t), relative. The errors proportional to the products (the
/// table entries, cos t's error, and the combination) scale with `K_S`;
/// sin t's error is Cⱼ·`SIN_T_TOTAL`·|t| absolute, and the result is at least
/// Cⱼ·|t|/(1 + 2⁻¹³) (a + t ≥ |t| − 2⁻³⁹ for j ≥ 1, sin y ≥ y·(1 − 2⁻¹⁶) on
/// these y; for j = 0 the result is sin t ≥ |t|·(1 − R²/6)). The reduction
/// adds its own term.
pub(in crate::transcendental) const SIN_FAST_TOTAL: f64 = K_S
    * (TRIG_TABLE + COS_T_TOTAL + TRIG_COMBINE)
    + SIN_T_TOTAL * (1.0 + neg_pow2(13))
    + TRIG_FAST_REDUCTION;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const SIN_FAST_BUDGET_HOLDS: () = assert!(SIN_FAST_TOTAL * SUM_SLACK <= TRIG_FAST_REL);

/// cos(a + t), relative: the products' errors scale with `K_C`, cos t's
/// error enters through Cⱼ·cos t ≤ `K_C`·cos(a + t), and sin t's through
/// Sⱼ·|t| ≤ 0.72·2⁻⁷ against a result at least 0.70, under 2⁻⁶ of it (for
/// j = 0 the result is cos t itself).
pub(in crate::transcendental) const COS_FAST_TOTAL: f64 = K_C
    * (TRIG_TABLE + COS_T_TOTAL + TRIG_COMBINE)
    + SIN_T_TOTAL * neg_pow2(6)
    + TRIG_FAST_REDUCTION;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const COS_FAST_BUDGET_HOLDS: () = assert!(COS_FAST_TOTAL * SUM_SLACK <= TRIG_FAST_REL);

/// The accurate reduction's relative error on r (`reduce_wide`'s rustdoc):
/// under 2⁻¹⁸⁹ for every finite double. sin r and cos r move by at most
/// that relative.
const TRIG_ACC_REDUCTION: f64 = neg_pow2(189);

/// The accurate sine series' truncation, relative: |E(r)| ≤ C·|r|/R over
/// |r| ≤ R = 13/16, against |sin r| ≥ |r|·(1 − R²/6) ≥ |r|/1.125 (R²/6 <
/// 0.1101, and 1/(1 − 0.1101) < 1.1237).
const SIN_ACC_POLY: f64 = t::SIN_ACCURATE_POLY_BOUND / t::ACC_R * 1.125;

/// The accurate cosine series' truncation, relative: an absolute claim C
/// against cos r ≥ cos(13/16) > 0.687 > 1/1.5.
const COS_ACC_POLY: f64 = t::COS_ACCURATE_POLY_BOUND * 1.5;

/// Horner's rule in r² over 22 steps. Each multiplication truncates by at
/// most 2⁻¹⁹¹ of |acc·r²| < 0.67 and each addition by 2⁻¹⁹¹ of |acc| ≤ 1, and
/// an error made at any step is later multiplied only by powers of r² < 1:
/// under 22·1.67·2⁻¹⁹¹ < 2⁻¹⁸⁵·⁵ absolute, against an accumulated sum of at
/// least 1 − R²/6 > 0.88 (sine) or cos R > 0.687 (cosine): under 2⁻¹⁸⁴·⁹.
/// r²'s own truncation (2⁻¹⁹¹ relative) moves the sum by under
/// 2⁻¹⁹¹·r²·|d acc/d(r²)| < 2⁻¹⁹²·⁵ of it, and sine's final product by r
/// adds 2⁻¹⁹¹: under 2⁻¹⁸⁴ in all.
const TRIG_ACC_HORNER: f64 = neg_pow2(184);

/// The accurate path's relative error before its one rounding, for either
/// output (the larger of the two polynomial terms).
pub(in crate::transcendental) const TRIG_ACC_TOTAL: f64 = (if SIN_ACC_POLY > COS_ACC_POLY {
    SIN_ACC_POLY
} else {
    COS_ACC_POLY
}) + TRIG_ACC_HORNER
    + TRIG_ACC_REDUCTION;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const TRIG_ACC_BUDGET_HOLDS: () = assert!(TRIG_ACC_TOTAL * SUM_SLACK <= neg_pow2(175));
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const TRIG_ACC_WITHIN_TARGET: () = assert!(TRIG_ACC_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for `sin` and `cos`: the largest run on their
/// completeness domains is 88 (`cos`), which needs 2^−(54 + 88 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const TRIG_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 88 + 1));

// ===========================================================================
// The functions
// ===========================================================================

/// The canonical quiet NaN.
const NAN: f64 = f64::from_bits(0x7FF8_0000_0000_0000);

/// The sine, of an angle in radians.
#[must_use]
pub const fn sin(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs >= 0x7FF0_0000_0000_0000 {
        return NAN; // NaN and ±∞ -> canonical NaN
    }
    if abs < t::X_TINY_SIN.to_bits() {
        return x; // |x| < X_TINY_SIN: sin x rounds to x (keeps ±0)
    }
    let ax = f64::from_bits(abs);
    let s = match fast_pair(ax) {
        Some((s, _)) => match round_dd(s, TRIG_FAST_REL) {
            Some(v) => v,
            None => sin_wide(ax).to_f64(),
        },
        None => sin_wide(ax).to_f64(),
    };
    if bits >> 63 == 1 { -s } else { s } // odd: negation is exact
}

/// The cosine, of an angle in radians.
#[must_use]
pub const fn cos(x: f64) -> f64 {
    let abs = x.to_bits() & 0x7FFF_FFFF_FFFF_FFFF;
    if abs >= 0x7FF0_0000_0000_0000 {
        return NAN; // NaN and ±∞ -> canonical NaN
    }
    if abs < t::X_TINY_COS.to_bits() {
        return 1.0; // |x| < X_TINY_COS: cos x rounds to 1 (includes ±0)
    }
    let ax = f64::from_bits(abs);
    match fast_pair(ax) {
        Some((_, c)) => match round_dd(c, TRIG_FAST_REL) {
            Some(v) => v,
            None => cos_wide(ax).to_f64(),
        },
        None => cos_wide(ax).to_f64(),
    }
}

/// The sine and cosine of one angle in radians, `(sin(x), cos(x))` bit for
/// bit, from one reduction and one kernel. Each component has its own
/// rounding test; if either is inconclusive, the accurate path computes both.
#[doc(alias = "sin_cos")]
#[must_use]
pub const fn sincos(x: f64) -> (f64, f64) {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs >= 0x7FF0_0000_0000_0000 {
        return (NAN, NAN);
    }
    if abs < t::X_TINY_SIN.to_bits() {
        return (x, cos(x)); // sin's tiny regime; cos handles its own
    }
    let ax = f64::from_bits(abs);
    let (s, c) = match fast_pair(ax) {
        Some((s, c)) => match (round_dd(s, TRIG_FAST_REL), round_dd(c, TRIG_FAST_REL)) {
            (Some(sv), Some(cv)) => (sv, cv),
            _ => wide_pair(ax),
        },
        None => wide_pair(ax),
    };
    (if bits >> 63 == 1 { -s } else { s }, c)
}

// ===========================================================================
// The fast path
// ===========================================================================

/// Negation of a double-double, exact.
#[inline]
pub(in crate::transcendental) const fn neg(a: Dd) -> Dd {
    Dd {
        hi: -a.hi,
        lo: -a.lo,
    }
}

/// sin|x| and cos|x| from the fast path for a = |x| (finite, at least
/// `X_TINY_COS`), or `None` when the reduction declines.
#[inline]
pub(in crate::transcendental) const fn fast_pair(a: f64) -> Option<(Dd, Dd)> {
    let Some(red) = reduce_fast(a) else {
        return None;
    };
    let r_neg = red.r.hi < 0.0;
    let (s_abs, c) = kernel_dd(if r_neg { neg(red.r) } else { red.r });
    let s = if r_neg { neg(s_abs) } else { s_abs }; // sin r
    Some(match red.q {
        0 => (s, c),
        1 => (c, neg(s)),
        2 => (neg(s), neg(c)),
        _ => (neg(c), s),
    })
}

/// sin a and cos a for a = |r| ≥ 0 (a.hi ≥ 0, a ≤ π/4 + 2⁻³¹), as
/// double-doubles (see the module doc for the method and the budget for the
/// bounds).
#[inline]
pub(in crate::transcendental) const fn kernel_dd(a: Dd) -> (Dd, Dd) {
    let j = roundeven(a.hi * 64.0); // 64·a.hi is exact; j in 0..=51
    // Exact: Sterbenz's lemma for j ≥ 1 (|a.hi − j/64| ≤ 1/128 ≤ (j/64)/2),
    // and a.hi itself for j = 0; the pairing with a.lo is a two-sum.
    let t = Dd::from_sum(a.hi - j * (1.0 / 64.0), a.lo);
    let th = t.hi;
    let z = th * th;
    // sin t = t + t³·P(t²), the polynomial of the `sin_fast` claim.
    let ps = t::SIN_FAST[0] + z * (t::SIN_FAST[1] + z * (t::SIN_FAST[2] + z * t::SIN_FAST[3]));
    let st = t.add_f64(th * z * ps);
    // cos t = 1 − t²/2 + t⁴·Q(t²), the polynomial of the `cos_fast` claim.
    let pc = t::COS_FAST[0] + z * (t::COS_FAST[1] + z * (t::COS_FAST[2] + z * t::COS_FAST[3]));
    let ct = Dd::from_f64(1.0)
        .add(t.mul(t).scale(-0.5))
        .add_f64(z * z * pc);
    let ji = j as usize;
    if ji == 0 {
        return (st, ct); // S₀ = 0, C₀ = 1
    }
    let (sh, sl, ch, cl) = t::SIN_COS_TABLE[ji];
    let sj = Dd { hi: sh, lo: sl };
    let cj = Dd { hi: ch, lo: cl };
    let sin = sj.mul(ct).add(cj.mul(st));
    let cos = cj.mul(ct).add(neg(sj.mul(st)));
    (sin, cos)
}

// ===========================================================================
// The accurate path
// ===========================================================================

/// sin r in the 192-bit number for |r| ≤ 13/16: r·Σᵢ (−1)ⁱ·r²ⁱ/(2i + 1)!
/// through r⁴⁵, by Horner's rule in r² (the polynomial of the `sin_accurate`
/// claim).
#[inline]
pub(in crate::transcendental) const fn sin_series(r: Wide) -> Wide {
    let r2 = r.mul(r);
    let mut acc = t::SIN_WIDE[22];
    let mut i = 22;
    while i > 0 {
        i -= 1;
        acc = acc.mul(r2).add(t::SIN_WIDE[i]);
    }
    acc.mul(r)
}

/// cos r in the 192-bit number for |r| ≤ 13/16: Σᵢ (−1)ⁱ·r²ⁱ/(2i)! through
/// r⁴⁴ (the polynomial of the `cos_accurate` claim).
#[inline]
pub(in crate::transcendental) const fn cos_series(r: Wide) -> Wide {
    let r2 = r.mul(r);
    let mut acc = t::COS_WIDE[22];
    let mut i = 22;
    while i > 0 {
        i -= 1;
        acc = acc.mul(r2).add(t::COS_WIDE[i]);
    }
    acc
}

/// sin|x| for a = |x| in the 192-bit number, within 2⁻¹⁶⁷ relative.
#[inline]
pub(in crate::transcendental) const fn sin_wide(a: f64) -> Wide {
    let (q, r) = reduce_wide(a);
    match q {
        0 => sin_series(r),
        1 => cos_series(r),
        2 => sin_series(r).neg(),
        _ => cos_series(r).neg(),
    }
}

/// cos|x| for a = |x| in the 192-bit number, within 2⁻¹⁶⁷ relative.
#[inline]
pub(in crate::transcendental) const fn cos_wide(a: f64) -> Wide {
    let (q, r) = reduce_wide(a);
    match q {
        0 => cos_series(r),
        1 => sin_series(r).neg(),
        2 => cos_series(r).neg(),
        _ => sin_series(r),
    }
}

/// sin|x| and cos|x| from one accurate reduction, each rounded once.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: q, r, and the two series s and c"
)]
const fn wide_pair(a: f64) -> (f64, f64) {
    let (q, r) = reduce_wide(a);
    let s = sin_series(r);
    let c = cos_series(r);
    let (sv, cv) = match q {
        0 => (s, c),
        1 => (c, s.neg()),
        2 => (s.neg(), c.neg()),
        _ => (c.neg(), s),
    };
    (sv.to_f64(), cv.to_f64())
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{cos_series, cos_wide, fast_pair, neg, sin_series, sin_wide};
    use crate::arith::dd::Dd;
    use crate::arith::wide::Wide;
    use crate::transcendental::circular::trig_tables as t;

    /// 2^k as a double, for |k| ≤ 1022.
    fn pow2(k: i32) -> f64 {
        f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
    }

    /// The published worst cases (Lefèvre–Muller 2003, Tables 8 and 10,
    /// pp. 18–19; the Handbook's Table 12.15, p. 456; the 2026 paper's
    /// Tables V and VI) and the full-range reduction worst case e = 5 below
    /// 2³⁰, evaluated **through the accurate path alone**, for both outputs.
    #[test]
    fn sin_cos_accurate_path_alone_decides_the_worst_cases() {
        for &(x, s, c) in &TRIG_HARD {
            let a = f64::from_bits(x);
            assert_eq!(
                sin_wide(a).to_f64().to_bits(),
                s,
                "accurate sin at {x:#018X}"
            );
            assert_eq!(
                cos_wide(a).to_f64().to_bits(),
                c,
                "accurate cos at {x:#018X}"
            );
        }
    }

    /// The accurate path alone on every row of the reduction table: the
    /// double closest to a nonzero multiple of π/2 in each binade from 2⁻¹
    /// to 2¹⁰²³, where the reduced argument is smallest and the reduction's
    /// relative precision is tested hardest.
    #[test]
    fn sin_cos_accurate_path_alone_on_every_reduction_row() {
        for &(x, s, c) in &t::REDUCTION_ROWS {
            let a = f64::from_bits(x);
            assert_eq!(
                sin_wide(a).to_f64().to_bits(),
                s,
                "accurate sin at {x:#018X}"
            );
            assert_eq!(
                cos_wide(a).to_f64().to_bits(),
                c,
                "accurate cos at {x:#018X}"
            );
        }
    }

    /// sin²r + cos²r = 1 on the accurate kernel, to 2⁻¹⁸² absolute, across
    /// |r| ≤ 13/16 (each series is within 2⁻¹⁸⁴ relative, so the sum is
    /// within about 2⁻¹⁸³).
    #[test]
    fn sin_cos_accurate_kernel_meets_pythagoras() {
        let one = Wide::from_f64(1.0);
        for r in [
            0.8125,
            -0.8,
            core::f64::consts::FRAC_PI_4,
            0.5,
            0.25,
            -0.125,
            pow2(-7),
            3.0 * pow2(-30),
        ] {
            let w = Wide::from_f64(r);
            let s = sin_series(w);
            let c = cos_series(w);
            let d = s.mul(s).add(c.mul(c)).sub(one);
            assert!(
                d.is_zero() || d.exp <= -182,
                "sin² + cos² − 1 = 2^{} at r = {r:e}",
                d.exp
            );
        }
    }

    /// sin 2r = 2·sin r·cos r on the accurate kernel, with 2r up to 0.8: the
    /// series at 2r is where a short series shows (dropping its last two
    /// terms leaves about 2⁻¹⁷⁹ at 0.8), against 2⁻¹⁸² asked here.
    #[test]
    fn sin_cos_accurate_kernel_meets_the_doubling_identity() {
        for r in [0.4, 0.39, 0.375, 0.3, 0.2, 0.1, pow2(-10), -0.35] {
            let w = Wide::from_f64(r);
            let lhs = sin_series(Wide::from_f64(2.0 * r)); // 2r is exact
            let mut rhs = sin_series(w).mul(cos_series(w));
            rhs.exp += 1;
            let d = lhs.sub(rhs);
            assert!(
                d.is_zero() || d.exp - lhs.exp <= -182,
                "sin 2r − 2 sin r cos r = 2^{} relative at r = {r:e}",
                d.exp - lhs.exp
            );
        }
    }

    /// The fast path against sin 2x = 2·sin x·cos x and cos 2x = 1 − 2·sin²x,
    /// at inputs chosen so that x and 2x fall in different table rows and
    /// quadrants, to 2⁻⁵⁸ relative (each output is within 2⁻⁶³; the identity
    /// loses a few bits).
    #[test]
    fn sin_cos_fast_kernel_meets_the_doubling_identity() {
        for x in [0.3, 0.7, 1.1, 2.5, 3.3, 10.0, 123.456, 1.0e5, 3.0e7] {
            let (Some((s1, c1)), Some((s2, c2))) = (fast_pair(x), fast_pair(2.0 * x)) else {
                panic!("the fast path declined at {x:e}")
            };
            // The identities in double-double, so their own rounding stays
            // near 2⁻¹⁰⁴.
            let two_sc = s1.mul(c1).scale(2.0);
            let one_minus = Dd::from_f64(1.0).add(neg(s1.mul(s1).scale(2.0)));
            let ds = s2.add(neg(two_sc));
            let dc = c2.add(neg(one_minus));
            let (ds, dc) = (ds.hi + ds.lo, dc.hi + dc.lo);
            assert!(ds.abs() <= pow2(-58), "sin 2x at x = {x:e}: {ds:e}");
            assert!(dc.abs() <= pow2(-58), "cos 2x at x = {x:e}: {dc:e}");
        }
    }

    /// How often the fast path declines (by reduction or by either rounding
    /// test) on a seeded sample: half uniform on (0, 2π·8), half log-uniform
    /// over the whole finite range. The fraction is a measured constant of
    /// the build; the assert is a loose ceiling that catches a fast path that
    /// has stopped accepting.
    #[test]
    fn sin_cos_fast_path_fraction_stays_small() {
        let mut state = 0x5EED_0000_0000_0007_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        let mut declined = 0_u32;
        let total = 65_536_u32;
        for i in 0..total {
            let x = if i % 2 == 0 {
                #[allow(
                    clippy::cast_precision_loss,
                    reason = "53 explicit bits survive the shift"
                )]
                let u = (next() >> 11) as f64 * pow2(-53);
                50.0 * u + t::X_TINY_SIN
            } else {
                f64::from_bits((990 + next() % 1056) << 52 | (next() & 0x000F_FFFF_FFFF_FFFF))
            };
            let ok = match fast_pair(x) {
                Some((s, c)) => {
                    crate::arith::ziv::round_dd(s, super::TRIG_FAST_REL).is_some()
                        && crate::arith::ziv::round_dd(c, super::TRIG_FAST_REL).is_some()
                }
                None => false,
            };
            if !ok {
                declined += 1;
            }
        }
        assert!(
            declined * 32 < total,
            "the fast path declined {declined} of {total}"
        );
    }

    /// The hard cases the accurate-path self-check runs: (x, sin x, cos x).
    static TRIG_HARD: [(u64, u64, u64); 33] = [
        (
            0x3EBE_0000_0000_01C2,
            0x3EBD_FFFF_FFFF_F02E,
            0x3FEF_FFFF_FFFF_C7C0,
        ), // sin run 72
        (
            0x3F85_98BA_E9E6_32F6,
            0x3F85_98A0_AEA4_8996,
            0x3FEF_FF8B_65D4_98E0,
        ), // sin run 59
        (
            0x3FDF_E767_739D_0F6D,
            0x3FDE_9950_730C_4696,
            0x3FEC_1B0B_5040_B269,
        ), // sin run 65
        (
            0x3FF9_21FB_5444_2D18,
            0x3FF0_0000_0000_0000,
            0x3C91_A626_3314_5C07,
        ), // sin run 54
        (
            0x4006_7567_4577_0A51,
            0x3FD4_FF35_0E41_2821,
            0xBFEE_3A94_FB5B_C497,
        ), // sin run 54
        (
            0x3E88_0000_0000_0009,
            0x3E87_FFFF_FFFF_FFE5,
            0x3FEF_FFFF_FFFF_FF70,
        ), // cos run 88
        (
            0x3E98_0000_0000_0024,
            0x3E97_FFFF_FFFF_FF94,
            0x3FEF_FFFF_FFFF_FDC0,
        ), // cos run 82
        (
            0x3ED2_0000_0000_0F30,
            0x3ED1_FFFF_FFFF_D270,
            0x3FEF_FFFF_FFFE_BC00,
        ), // cos run 60
        (
            0x3F60_6B50_5550_E6B2,
            0x3F60_6B4F_9CE1_7224,
            0x3FEF_FFFB_C9A3_FBFE,
        ), // cos run 58
        (
            0x3F99_7CCD_3D2C_438F,
            0x3F99_7C20_C67F_B53E,
            0x3FEF_FD76_6BA8_70A9,
        ), // cos run 55
        (
            0x3FF6_B8A6_273D_7C21,
            0x3FEF_A322_52B3_3447,
            0x3FC3_37FC_5B07_2C53,
        ), // cos run 54
        (
            0x3ECE_0000_0000_0708,
            0x3ECD_FFFF_FFFF_C0B8,
            0x3FEF_FFFF_FFFF_1F00,
        ), // sin run 66
        (
            0x3EDE_0000_0000_1C20,
            0x3EDD_FFFF_FFFF_02E0,
            0x3FEF_FFFF_FFFC_7C00,
        ), // sin run 60
        (
            0x4003_4EC2_F9FC_9C00,
            0x3FE5_4B99_C577_E0E9,
            0xBFE7_E2A5_C30E_1D6D,
        ), // cos run 58
        (
            0x7DEE_009C_5314_8BE1,
            0x3FF0_0000_0000_0000,
            0x3C42_95A3_B0A6_4B1D,
        ), // sin run 64
        (
            0x75BC_FE48_2285_F8ED,
            0xBFF0_0000_0000_0000,
            0xBC4D_08F5_9C32_BFA3,
        ), // sin run 63
        (
            0x7506_AC5B_262C_A1FF,
            0x3FF0_0000_0000_0000,
            0xBC21_4AE7_2E6B_A22F,
        ), // sin run 68; e = 849
        (
            0x6A7D_B41F_3CB7_1D7B,
            0x3FF0_0000_0000_0000,
            0x3C4E_0987_8D22_E29D,
        ), // sin run 63
        (
            0x6404_C96C_1113_4D36,
            0xBFF0_0000_0000_0000,
            0x3C46_EC67_BCF7_7522,
        ), // sin run 63
        (
            0x4C4E_7E44_A78A_C18C,
            0xBFF0_0000_0000_0000,
            0x3C4E_D415_F54C_8CB8,
        ), // sin run 63
        (
            0x4872_3028_0C47_F5C1,
            0x3FD1_4697_AF11_ECA3,
            0xBFEE_CFE7_7A73_E8A9,
        ), // sin run 63
        (
            0x4825_04CA_C51F_1EAF,
            0xBFF0_0000_0000_0000,
            0xBC40_CB60_4D34_F341,
        ), // sin run 64
        (
            0x416B_951F_1572_EBA5,
            0xBFF0_0000_0000_0000,
            0xBC3F_54F5_227A_4E84,
        ), // sin run 65
        (
            0x7ED5_AFB7_1071_05D9,
            0x3FD9_6F3E_6965_D88D,
            0x3FED_5D4C_A48E_DB0C,
        ), // cos run 62
        (
            0x7DFE_009C_5314_8BE1,
            0x3C52_95A3_B0A6_4B1D,
            0xBFF0_0000_0000_0000,
        ), // cos run 62
        (
            0x794B_7FE8_9BF8_6037,
            0xBFEF_D660_9CD0_2840,
            0xBFB9_C5FF_BE23_8B59,
        ), // cos run 62
        (
            0x7536_AC5B_262C_A1FF,
            0x3C51_4AE7_2E6B_A22F,
            0x3FF0_0000_0000_0000,
        ), // cos run 62
        (
            0x7526_AC5B_262C_A1FF,
            0x3C41_4AE7_2E6B_A22F,
            0x3FF0_0000_0000_0000,
        ), // cos run 64
        (
            0x7516_AC5B_262C_A1FF,
            0xBC31_4AE7_2E6B_A22F,
            0xBFF0_0000_0000_0000,
        ), // cos run 66
        (
            0x51C1_FA76_7506_79FC,
            0x3FEF_2E79_1F7D_3953,
            0x3FCC_C3AE_20EE_7387,
        ), // cos run 62
        (
            0x4835_04CA_C51F_1EAF,
            0x3C50_CB60_4D34_F341,
            0xBFF0_0000_0000_0000,
        ), // cos run 62
        (
            0x417B_951F_1572_EBA5,
            0x3C4F_54F5_227A_4E84,
            0xBFF0_0000_0000_0000,
        ), // cos run 63
        (
            0x4046_C6CB_C45D_C8DE,
            0x3FF0_0000_0000_0000,
            0xBC26_D61B_58C9_9C43,
        ), // e = 5, below 2^30
    ];
}
