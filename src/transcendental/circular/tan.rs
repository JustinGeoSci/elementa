// src/transcendental/circular/tan.rs

//! The tangent, correctly rounded over the whole double range.
//!
//! # Method (Ziv's two steps)
//!
//! tan is the quotient of the sine and cosine kernels of [`super::sincos`],
//! with no table or polynomial of its own. The definition is IEEE 754-2019
//! Table 9.1 (continued), p. 60, in radians (the note under the table). tan
//! is odd, so it is computed from |x| and the sign is applied at the end,
//! exactly.
//!
//! **Reduction.** x = k·(π/2) + r with q = k mod 4 ([`super::reduce`]), the
//! same reduction as the sine and cosine: Cody–Waite below 2²⁰ and integer
//! Payne–Hanek above on the fast path (which declines when |r| < 2⁻²⁰ and
//! k ≠ 0), Payne–Hanek everywhere on the accurate path.
//!
//! **Quadrant.** tan has period π, so tan|x| = tan r for q even and
//! −cot r = −cos r / sin r for q odd. In even quadrants the divisor is
//! cos r ≥ cos(π/4 + 2⁻³¹) > 0.70; in odd quadrants it is sin r, and every
//! odd quadrant has k ≠ 0, so the fast path runs only where |r| ≥ 2⁻²⁰.
//!
//! **Fast path.** The sine and cosine kernel on |r| gives sin|r| and cos|r|
//! as double-doubles, each within its stated relative bound
//! (`SIN_FAST_TOTAL`, `COS_FAST_TOTAL`), the reduction's own error
//! included. The magnitude sin|r|/cos|r| (q even) or cos|r|/sin|r| (q odd)
//! is formed by the double-double division (16u² relative), rounded by the
//! exact rounding test with ε = 2⁻⁶³, and given the sign of r, flipped for
//! q odd. Both operands are positive and normal: sin|r| ≥ sin(2⁻²⁷) when
//! k = 0 (r = x, at least the tiny threshold) and at least sin(2⁻²⁰) when
//! k ≠ 0, so the quotient lies between 2⁻²⁸ and 2²¹ and the division's
//! precondition holds.
//!
//! **Accurate path.** r from the accurate reduction (within 2⁻¹⁸⁹ relative)
//! and the 192-bit series of sin r and cos r on |r| ≤ 13/16, each within
//! `TRIG_ACC_TOTAL`; the quotient by the 192-bit division (2⁻¹⁸⁷), negated
//! for q odd, and rounded once.
//!
//! # Correct rounding
//!
//! An accepted fast result is correctly rounded: the bound is rigorous and
//! the test exact ([`round_dd`]). The accurate path is within 2⁻¹⁷⁰
//! relative. CORE-MATH's `tan.wc` (commit `42b48ae7`) lists every input
//! with at least 43 identical bits after the rounding bit over two
//! overlapping domains: [0x1.d12ed0af1a27ep−27, 10.5π) (lines 1730–1732, a
//! `BaCSeL` search with `-m 44`, plus the one value it missed, line 32122)
//! and [2⁴, 2¹⁰²⁴) (lines 32148–32149, and the search of Lefèvre, Ly, and
//! Zimmermann, ARITH 2026, §V, p. 120). The largest run in those domains is
//! 78 (near 1.875·2⁻²²), which needs 2^−(54 + 78 + 1), inside the target.
//! Lefèvre and Muller (2003, Table 12, p. 20), the Handbook of
//! Floating-Point Arithmetic (Muller et al., 2010, Table 12.15, p. 456),
//! and the 2026 paper's Table VII (p. 120) are second sources and agree.
//! The rest:
//!
//! - **|x| < `X_TINY_TAN`: tan x rounds to x.** For 0 < x < 2⁻²⁰,
//!   x < tan x < x + x³/3 + x⁵/7, so the result lies above x, in the same
//!   binade (no halving of the gap arises below a power of two). It rounds
//!   to x while tan x − x is below half the gap above x: about
//!   ∛3·2^(−80/3) (Lefèvre and Muller 2003, Table 2, p. 9). No tie is
//!   possible: tan x is irrational at every nonzero double. `X_TINY_TAN` is
//!   the generator's exact first double whose tangent does not round to
//!   itself, 0x1.d12ed0af1a27fp−27, one double above `tan.wc`'s range
//!   start: the file lists the start itself as a hard case, and its tangent
//!   still rounds to itself, so the domain and the tiny regime meet with
//!   no gap. Subnormal inputs lie far inside. Negative x by oddness.
//! - **No overflow or underflow.** For k ≠ 0 the reduced argument is never
//!   below 2⁻⁶⁰·⁸⁸⁸ in magnitude (Handbook §11.2, p. 384), so |tan x| < 2⁶¹;
//!   for k = 0, |tan x| ≥ |x| keeps small results at least the tiny
//!   threshold. Every result is a normal double.
//!
//! The bounds are sums of named terms in the "Error budgets" section below,
//! each checked at compile time; the sine and cosine terms are the
//! budgets of [`super::sincos`].
//!
//! # Special values
//!
//! `tan(NaN)` and `tan(±∞)` are the canonical NaN; `tan(±0) = ±0`; for
//! |x| < `X_TINY_TAN`, `tan(x)` is exactly x.

use super::reduce::{reduce_fast, reduce_wide};
use super::sincos::{
    COS_FAST_TOTAL, SIN_FAST_TOTAL, TRIG_ACC_TOTAL, cos_series, kernel_dd, neg, sin_series,
};
use super::tan_tables as tt;
use crate::arith::dd::Dd;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms; every stated total has a named
// compile-time check (named rather than `const _`, so Rust 1.88's dead-code
// pass sees the terms used). u = 2⁻⁵³.

/// The fast path's stated relative bound, the ε the rounding test uses.
const TAN_FAST_REL: f64 = neg_pow2(63);

/// The double-double division's bound, 16u² relative (`Dd::div`).
const DD_DIV: f64 = neg_pow2(102);

/// The fast quotient's relative error. With sin|r| and cos|r| computed
/// within e₁ = `SIN_FAST_TOTAL` and e₂ = `COS_FAST_TOTAL` relative (each
/// including the reduction's error on r), either ratio is within
/// (e₁ + e₂)/(1 − max(e₁, e₂)) of the exact ratio of the computed
/// operands' targets, and the division adds `DD_DIV`. The reduction's error
/// is counted correctly by the sum: sin and cos of the same perturbed r
/// form tan of that r, whose relative change is at most 2r/sin 2r ≤ π/2
/// times r's, and each operand's term already carries r's relative error
/// once. The factor 1 + 2⁻⁶⁰ covers the denominator and the cross term.
const TAN_FAST_TOTAL: f64 = (SIN_FAST_TOTAL + COS_FAST_TOTAL) * (1.0 + neg_pow2(60)) + DD_DIV;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const TAN_FAST_BUDGET_HOLDS: () = assert!(TAN_FAST_TOTAL * SUM_SLACK <= TAN_FAST_REL);

/// The 192-bit division's bound, 2⁻¹⁸⁷ relative (`Wide::div`).
const WIDE_DIV: f64 = neg_pow2(187);

/// The accurate quotient's relative error before its one rounding: each
/// series is within `TRIG_ACC_TOTAL` relative (the reduction's 2⁻¹⁸⁹
/// included), so their ratio is within twice that (the factor 1 + 2⁻¹⁰⁰
/// covers the cross term and the denominator), plus the division.
/// Negation is exact.
const TAN_ACC_TOTAL: f64 = 2.0 * TRIG_ACC_TOTAL * (1.0 + neg_pow2(100)) + WIDE_DIV;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const TAN_ACC_BUDGET_HOLDS: () = assert!(TAN_ACC_TOTAL * SUM_SLACK <= neg_pow2(170));
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const TAN_ACC_WITHIN_TARGET: () = assert!(TAN_ACC_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for `tan`: the largest run on its completeness
/// domains is 78, which needs 2^−(54 + 78 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const TAN_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 78 + 1));

// ===========================================================================
// The function
// ===========================================================================

/// The canonical quiet NaN.
const NAN: f64 = f64::from_bits(0x7FF8_0000_0000_0000);

/// The tangent, of an angle in radians.
#[must_use]
pub const fn tan(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs >= 0x7FF0_0000_0000_0000 {
        return NAN; // NaN and ±∞ -> canonical NaN
    }
    if abs < tt::X_TINY_TAN.to_bits() {
        return x; // |x| < X_TINY_TAN: tan x rounds to x (keeps ±0)
    }
    let ax = f64::from_bits(abs);
    let v = match tan_fast(ax) {
        Some(v) => v,
        None => tan_wide(ax).to_f64(),
    };
    if bits >> 63 == 1 { -v } else { v } // odd: negation is exact
}

// ===========================================================================
// The two paths
// ===========================================================================

/// tan|x| from the fast path for a = |x| (finite, at least `X_TINY_TAN`),
/// or `None` when the reduction declines or the rounding test is
/// inconclusive.
#[inline]
const fn tan_fast(a: f64) -> Option<f64> {
    let Some(red) = reduce_fast(a) else {
        return None;
    };
    let r_neg = red.r.hi < 0.0;
    let (sr, cr) = kernel_dd(if r_neg { neg(red.r) } else { red.r }); // sin|r|, cos|r|
    let odd = red.q & 1 == 1;
    // |tan r| for q even, |cot r| for q odd; both operands positive.
    let mag: Dd = if odd { cr.div(sr) } else { sr.div(cr) };
    let Some(v) = round_dd(mag, TAN_FAST_REL) else {
        return None;
    };
    // tan r takes r's sign; q odd gives −cot r, the opposite sign.
    Some(if r_neg == odd { v } else { -v })
}

/// tan|x| for a = |x| in the 192-bit number, within 2⁻¹⁷⁰ relative.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: q, r, and the two series s and c"
)]
pub(in crate::transcendental) const fn tan_wide(a: f64) -> Wide {
    let (q, r) = reduce_wide(a);
    let s = sin_series(r);
    let c = cos_series(r);
    if q & 1 == 0 { s.div(c) } else { c.div(s).neg() }
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{tan_fast, tan_wide};
    use crate::arith::wide::Wide;
    use crate::transcendental::circular::tan_tables as tt;

    /// The relative difference |a − b|/|b| is at most 2^−k.
    fn within(a: Wide, b: Wide, k: i32) -> bool {
        let d = a.sub(b);
        d.is_zero() || d.exp <= b.exp - k
    }

    /// The published worst cases (Lefèvre–Muller 2003, Table 12, p. 20; the
    /// Handbook's Table 12.15, p. 456; the 2026 paper's Table VII, p. 120),
    /// `tan.wc`'s missed value, range start, and largest double, and the two
    /// reduction worst cases, evaluated **through the accurate path alone**.
    #[test]
    fn tan_accurate_path_alone_decides_the_worst_cases() {
        for &(x, want) in &TAN_HARD {
            let got = tan_wide(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "accurate tan at {x:#018X}");
        }
    }

    /// The accurate path alone on every row of the reduction table, where
    /// the reduced argument is smallest: in odd quadrants that makes the
    /// divisor smallest and the result largest.
    #[test]
    fn tan_accurate_path_alone_on_every_reduction_row() {
        for &(x, want) in &tt::TAN_REDUCTION_ROWS {
            let got = tan_wide(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "accurate tan at {x:#018X}");
        }
    }

    /// The accurate path against six reference values that come from no
    /// kernel of ours (mpmath at 400 bits, rounded to 192 bits), to 2⁻¹⁷⁸
    /// relative: within `TAN_ACC_TOTAL` (under 2⁻¹⁸²·⁸) plus the reference's
    /// 2⁻¹⁹² and the subtraction's truncation. An error that scaled every
    /// accurate result by one factor would pass an identity built from the
    /// same kernel; it cannot pass this.
    #[test]
    fn tan_accurate_path_matches_the_reference_values() {
        for &(x, want) in &tt::TAN_REFERENCE {
            let got = tan_wide(f64::from_bits(x));
            assert!(within(got, want, 179), "tan reference at {x:#018X}");
        }
    }

    /// tan 2a = 2·tan a/(1 − tan²a) in the 192-bit number, with a and 2a in
    /// different kernel rows and, for most, different quadrants. Each side's
    /// tangent is within `TAN_ACC_TOTAL` (under 2⁻¹⁸²·⁸) relative; the right
    /// side amplifies tan a's error by (1 + tan²a)/|1 − tan²a|, which the
    /// arguments keep below 2.5 (asserted), and its own operations add a few
    /// 2⁻¹⁹¹: the sides agree within 2⁻¹⁸⁰·⁶, checked at 2⁻¹⁷⁸ relative.
    #[test]
    fn tan_accurate_doubling_identity_holds() {
        let one = Wide::from_f64(1.0);
        let two = Wide::from_f64(2.0);
        for a in [
            0.3,
            0.55,
            1.2,
            2.0,
            3.3,
            10.0,
            1e6,
            1e22,
            2.793_967_723_846_435_5e-9,
        ] {
            let t = tan_wide(a);
            let t2 = t.mul(t);
            let den = one.sub(t2);
            let amp = one.add(t2).to_f64() / den.to_f64();
            assert!(amp.abs() < 2.5, "amplification at {a}");
            let rhs = two.mul(t).div(den);
            let lhs = tan_wide(2.0 * a);
            assert!(within(lhs, rhs, 179), "doubling at {a}");
        }
    }

    /// Wherever the fast path accepts a named case or a reduction row, it
    /// agrees with the accurate path and the decided result. It declines on
    /// nearly all of them (the named cases are hard to round, and most rows
    /// have |r| < 2⁻²⁰); it accepts 10.
    #[test]
    fn tan_fast_path_agrees_with_the_accurate_path_where_it_accepts() {
        let mut accepted = 0;
        for &(x, want) in TAN_HARD.iter().chain(tt::TAN_REDUCTION_ROWS.iter()) {
            let a = f64::from_bits(x);
            if let Some(v) = tan_fast(a) {
                accepted += 1;
                assert_eq!(v.to_bits(), want, "fast tan at {x:#018X}");
                assert_eq!(tan_wide(a).to_f64().to_bits(), want);
            }
        }
        assert!(accepted >= 10, "the fast path accepted only {accepted}");
    }

    /// The fast path declines rarely on ordinary inputs: at most one in 32
    /// over a deterministic spread of arguments from 2⁻²⁰ to 2¹⁰⁰⁰
    /// (measured about one in 300; ε = 2⁻⁶³).
    #[test]
    fn tan_fast_path_fraction_stays_small() {
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut declined = 0;
        let total = 4096;
        for _ in 0..total {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let e = 1003 + (state >> 54) % 1020;
            let a = f64::from_bits((e << 52) | (state & 0x000F_FFFF_FFFF_FFFF));
            if tan_fast(a).is_none() {
                declined += 1;
            }
        }
        assert!(declined * 32 <= total, "declined {declined} of {total}");
    }

    /// (x, RN(tan x)) for the named cases: the published tables, `tan.wc`'s
    /// landmarks, and the reduction worst cases.
    static TAN_HARD: [(u64, u64); 21] = [
        (0x3E9D_FFFF_FFFF_FF1F, 0x3E9E_0000_0000_0151), // Lefèvre–Muller 2003, Table 12, run 78
        (0x3ED6_7FFF_FFFF_A114, 0x3ED6_8000_0000_8E62), // Lefèvre–Muller 2003, Table 12, run 57
        (0x3FA5_0486_B2F8_7014, 0x3FA5_078C_EBFF_9C73), // Lefèvre–Muller 2003, Table 12, run 57
        (0x3FE4_6AC3_7224_3536, 0x3FE7_BA49_F739_829F), // Lefèvre–Muller 2003, Table 12, run 54
        (0x3EAD_FFFF_FFFF_FC7C, 0x3EAE_0000_0000_0546), // Handbook Table 12.15, run 72
        (0x3EBD_FFFF_FFFF_F1F0, 0x3EBE_0000_0000_1518), // Handbook Table 12.15, run 66
        (0x3EC6_7FFF_FFFF_E845, 0x3EC6_8000_0000_2398), // Handbook Table 12.15, run 63
        (0x3ECD_FFFF_FFFF_C7C0, 0x3ECE_0000_0000_5460), // Handbook Table 12.15, run 60
        (0x7DD2_0E3E_80D2_B617, 0xBFF2_7943_1C19_7268), // 2026 paper, Table VII, run 61
        (0x7B89_4BB9_0326_441A, 0xBFD4_7961_266F_4FF9), // 2026 paper, Table VII, run 61
        (0x7B75_2042_B555_71C6, 0xBFFD_4590_0FA2_FAA8), // 2026 paper, Table VII, run 60
        (0x6A8F_E6E5_3019_4AF6, 0x4014_0495_343C_D858), // 2026 paper, Table VII, run 62
        (0x6418_B4C4_B528_E351, 0xBFF9_7C59_36BB_3B2B), // 2026 paper, Table VII, run 60
        (0x5435_7237_795E_9208, 0x3FE5_E6A7_B573_6BE9), // 2026 paper, Table VII, run 61
        (0x403F_671D_E534_C343, 0xBF8A_E286_36A9_E898), // tan.wc: the value its search missed
        (0x3E4D_12ED_0AF1_A27E, 0x3E4D_12ED_0AF1_A27E), // tan.wc: range start (rounds to x)
        (0x3E4D_12ED_0AF1_A27F, 0x3E4D_12ED_0AF1_A280), // the tiny threshold
        (0x3E4D_12ED_0AF1_A280, 0x3E4D_12ED_0AF1_A281), // tan.wc
        (0x7FEF_FFFF_FFFF_FFFF, 0xBF74_530C_FE72_9484), // the largest double
        (0x7506_AC5B_262C_A1FF, 0xC3BD_9BA9_A797_5636), // reduction worst case, e = 849
        (0x4046_C6CB_C45D_C8DE, 0xC3B6_6B9E_BC48_50C6), // reduction worst case below 2^30, e = 5
    ];
}
