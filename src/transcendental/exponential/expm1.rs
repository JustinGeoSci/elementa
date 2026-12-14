// src/transcendental/exponential/expm1.rs

//! `expm1(x) = eˣ − 1`, correctly rounded, accurate near zero where
//! `eˣ − 1 ≈ x` and a naive `exp(x) − 1` would lose every significant bit.
//!
//! # Method
//!
//! For |x| < 2⁻⁹ the series eˣ − 1 = x + x²/2 + x³·(1/6 + x/24 + …) is summed
//! directly in double-double, so the leading term x is exact and relative
//! precision is kept at tiny x. For larger x the shared `exp` reduction gives
//! 2ᵐ·2^(j/128)·eʳ, from which 1 is subtracted in double-double; the
//! subtraction amplifies the exponential's relative error by eˣ/|eˣ − 1|, at
//! most about 2⁹ at the threshold (the budget below absorbs it). Ziv's test
//! decides; the accurate path uses the series of eˣ − 1 directly, to degree
//! 22, for |x| < 2⁻⁵ (keeping relative precision; the truncation's
//! machine-checked `expm1_accurate` claim is 2⁻¹⁸⁷,
//! `EXPM1_ACCURATE_POLY_BOUND`) and `exp_wide(x) − 1` otherwise, rounding
//! once.
//!
//! # The bounds
//!
//! Every bound is a sum of named terms in the "Error budgets" section
//! below, each checked at compile time against its stated total, and the
//! polynomial terms are the machine-checked claims from `exp_tables.rs`.
//! An absolute claim C over |x| ≤ R becomes the relative bound C/R here,
//! which needs a word: the checker proved each of these claims by its
//! series route (the `.bound` file reports 0 subintervals), so C bounds
//! the majorant Σ |aₖ|·Rᵏ of the error E(x) = Σ aₖxᵏ, and every power in
//! it is at least 1 (the constant coefficient is exact, and eˣ − 1 has
//! none). Then |E(x)|/|x| ≤ Σ |aₖ|·|x|ᵏ⁻¹ ≤ Σ |aₖ|·Rᵏ⁻¹ ≤ C/R for every
//! |x| ≤ R. A bound proven by subdivision would give only sup |E| ≤ C,
//! which says nothing relative near 0. That bound is relative to x; turning
//! it into one relative to eˣ − 1 needs a lower bound on |eˣ − 1|. For
//! x > 0, eˣ − 1 ≥ x; for x < 0, 1 − eˣ ≥ |x| − x²/2 = |x|·(1 − |x|/2). So
//! |x|/|eˣ − 1| ≤ 1/(1 − R/2) on |x| ≤ R, and each branch's budget carries
//! that factor (`SMALL_X_TO_RESULT`, `ACC_X_TO_RESULT`).
//!
//! # The gaps outside the worst-case domain
//!
//! The completeness domain for `expm1` (CORE-MATH's `expm1.wc`, commit
//! `fd1314b1`) ends where the function stops being interesting; each gap is
//! closed by an analytic argument plus a direct oracle check of the 32 doubles
//! on each side of every threshold (the curated seam tests):
//!
//! - **|x| < `X_TINY_M1` rounds to x** (`X_TINY_M1` ≈ √2·2⁻⁵³). The error
//!   is e(x) = eˣ − 1 − x = x²/2 + x³/6 + ⋯, strictly between x²/2·(1 − |x|)
//!   and x²/2·(1 + x) for |x| ≤ ½. **Positive x:** the result lies above x,
//!   where the gap is ulp(x), and in x's binade [2⁻ᵏ⁻¹, 2⁻ᵏ) the demand
//!   e(x) < ulp(x)/2 = 2⁻ᵏ⁻⁵⁴ follows from x²/2 < 2⁻ᵏ⁻⁵⁴, that is
//!   x < √2·2⁻⁵³·√(2⁻ᵏ⁺⁵²/2), weakest in the top binade, where it is
//!   exactly x < `X_TINY_M1`. **Negative x:** e(x) > 0 pulls the value
//!   toward zero, where at a binade edge x = −2⁻ᵏ the next double is only
//!   ulp/4 away; the demand x²/2 < 2⁻ᵏ⁻⁵⁴ at x = −2⁻ᵏ reads
//!   2⁻²ᵏ⁻¹ ≤ 2⁻ᵏ⁻⁵⁴, an equality at k = 53, and the cubic term
//!   −|x|³/6 < 0 makes e(x) strictly smaller, so even x = −2⁻⁵³ rounds to
//!   itself. Off the edges the gap is ulp/2 and the positive argument
//!   applies. No tie is possible: eˣ − 1 is irrational at every nonzero
//!   double. The threshold doubles ±`X_TINY_M1` run through the full path
//!   (the positive one in fact rounds one ulp away from x, which the seam
//!   test pins).
//! - **x < `X_M1` gives −1.** There eˣ < 2⁻⁵⁴, so eˣ − 1 lies in
//!   (−1, −1 + 2⁻⁵⁴); the nearest doubles are −1 and −1 + 2⁻⁵³, and the
//!   value sits below their midpoint −1 + 2⁻⁵⁴, so it rounds to −1.
//! - **Overflow.** The threshold is `X_OVF`, shared with `exp`:
//!   subtracting 1 moves the overflow boundary by 2⁻¹⁰²⁴ relative, far
//!   below the ≈2⁻⁴³ relative spacing of eˣ between consecutive doubles
//!   near 709.78, so no double's result can change side; the seam test
//!   confirms both functions flip to +∞ at the same input.
//!
//! # Special values
//!
//! `expm1(NaN)` is the canonical NaN; `expm1(±0) = ±0` (sign kept);
//! `expm1(+∞) = +∞`, `expm1(−∞) = −1`; above `X_OVF`, `+∞`; below `X_M1`
//! (about −37.43), `−1`; for `|x| < X_TINY_M1`, exactly `x`.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::cast_possible_wrap,
    reason = "the casts are the shared reduction's integer bookkeeping, with \
              the same proven bounds as in `exp` (|k| ≤ 2^17; j in 0..128; \
              m in ±2^10)"
)]

use super::exp;
use super::exp::{SUM_SLACK, neg_pow2};
use super::exp_tables as t;
use crate::arith::dd::Dd;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;

/// The small-argument threshold, 2⁻⁹. Below it the direct series keeps
/// relative precision; at and above it the reduced form's cancellation
/// costs at most the 513-fold amplification `AMP_FAST` covers.
const SMALL: f64 = neg_pow2(9);

/// The accurate path's crossover, 2⁻⁵, as bits: below it the direct
/// series, at and above it `exp_wide(x) − 1`.
const CROSSOVER: u64 = (1023_u64 - 5) << 52;

// ===========================================================================
// Error budgets
// ===========================================================================

/// The fast path's stated relative bound, the ε the rounding test uses on
/// both branches.
const EXPM1_FAST_REL: f64 = neg_pow2(62);

/// Small branch: |x|/|eˣ − 1| ≤ 1/(1 − 2⁻¹⁰) < 1 + 2⁻⁹ on |x| < 2⁻⁹ (see
/// "The bounds" above). It turns the terms stated relative to x into terms
/// relative to the result.
const SMALL_X_TO_RESULT: f64 = 1.0 + neg_pow2(9);

/// Small branch: the degree-6 truncation relative to the result: the absolute
/// machine-checked `expm1_small` claim over |x| ≤ 2⁻⁹
/// (`EXPM1_SMALL_POLY_BOUND`) divided by 2⁻⁹, which is relative to x (see "The
/// bounds" above), times `SMALL_X_TO_RESULT`: about 2⁻⁶⁶.
const SMALL_POLY_REL: f64 = t::EXPM1_SMALL_POLY_BOUND / SMALL * SMALL_X_TO_RESULT;

/// Small branch: the doubles feeding the x³ term. The tail (four roundings
/// of values below 0.17) errs by under 2⁻⁵³·⁵ absolute; the cube x·x·x by
/// two roundings, 2·2⁻⁵³ of |x|³; the product cube·tail by one more. Against
/// the term's size |x|³/6 these sum to under 4·2⁻⁵³ of it, and |x|³/6 is
/// below 2⁻²⁰·⁵·|x| on the branch: under 2⁻⁷¹·⁵ relative to x, so under
/// 2⁻⁷¹·⁴ relative to the result (`SMALL_X_TO_RESULT`), bounded by 2⁻⁷⁰.
const SMALL_TAIL: f64 = neg_pow2(70);

/// Small branch: the double-double additions. x and x²/2 have opposite
/// signs only when x < 0, and then |x + x²/2| ≥ |x|·(1 − 2⁻¹⁰), so the two
/// additions' absolute bounds (4u² and 2u² of operands at most
/// |x|·(1 + 2⁻⁹)) stay under 7u² of the result: below 2⁻¹⁰¹.
const SMALL_DD: f64 = neg_pow2(101);

/// Small branch, total relative error.
pub(in crate::transcendental) const SMALL_TOTAL: f64 = SMALL_POLY_REL + SMALL_TAIL + SMALL_DD;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const SMALL_BUDGET_HOLDS: () = assert!(SMALL_TOTAL * SUM_SLACK <= EXPM1_FAST_REL);

/// eˣ/|eˣ − 1| on |x| ≥ 2⁻⁹: it decreases in |x| on each side, with
/// 1/(1 − e^(−2⁻⁹)) = 512.5… at 2⁻⁹ and 1/(e^(2⁻⁹) − 1) = 511.5… at −2⁻⁹.
const AMP_FAST: f64 = 513.0;

/// Reduced branch: subtracting 1 adds at most 2u²·(|m| + 1) absolute, and
/// (|m| + 1)/|m − 1| ≤ 2·`AMP_FAST`, so under 2u²·1026 < 2⁻⁹⁵·⁹ relative,
/// bounded by 2⁻⁹⁴.
const REDUCED_SUB: f64 = neg_pow2(94);

/// Reduced branch, total relative error: the exponential mantissa's
/// relative error (`exp`'s fast-path total, not its stated ε), amplified by
/// the cancellation, plus the subtraction.
pub(in crate::transcendental) const REDUCED_TOTAL: f64 =
    exp::EXP_FAST_TOTAL * AMP_FAST + REDUCED_SUB;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const REDUCED_BUDGET_HOLDS: () = assert!(REDUCED_TOTAL * SUM_SLACK <= EXPM1_FAST_REL);

/// Accurate direct branch: |x|/|eˣ − 1| ≤ 1/(1 − 2⁻⁶) < 1 + 2⁻⁵ on
/// |x| < 2⁻⁵ (see "The bounds" above).
const ACC_X_TO_RESULT: f64 = 1.0 + neg_pow2(5);

/// Accurate direct branch: the degree-22 truncation relative to the result:
/// the absolute claim over |x| ≤ 2⁻⁵ divided by 2⁻⁵, which is relative to x
/// (see "The bounds"), times `ACC_X_TO_RESULT`: about 2⁻¹⁸².
const ACC_POLY_REL: f64 =
    t::EXPM1_ACCURATE_POLY_BOUND / f64::from_bits(CROSSOVER) * ACC_X_TO_RESULT;

/// Accurate direct branch: Horner over 22 steps, each truncating by at
/// most 2⁻¹⁹¹ of |acc·r| < 0.032 and of |acc| < 1.017, errors afterward
/// multiplied by powers of r below 1: under 22·1.05·2⁻¹⁹¹ < 2⁻¹⁸⁶·⁵ absolute
/// on acc ≥ 0.984, so under 2⁻¹⁸⁶·⁴ relative; the final product by x adds
/// 2⁻¹⁹¹. Bounded by 2⁻¹⁸⁵.
const ACC_HORNER: f64 = neg_pow2(185);

/// Accurate direct branch, total relative error.
pub(in crate::transcendental) const ACC_DIRECT_TOTAL: f64 = ACC_POLY_REL + ACC_HORNER;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ACC_DIRECT_BUDGET_HOLDS: () = assert!(ACC_DIRECT_TOTAL * SUM_SLACK <= exp::ACCURATE_TARGET);

/// eˣ/|eˣ − 1| on |x| ≥ 2⁻⁵: decreasing in |x| on each side, with
/// 1/(1 − e^(−2⁻⁵)) = 32.50… at 2⁻⁵ and 31.50… at −2⁻⁵.
const AMP_ACC: f64 = 33.0;

/// Accurate subtraction branch, total relative error: `exp`'s accurate
/// total amplified by the cancellation, plus the subtraction's own
/// truncation of 2⁻¹⁹¹ of the result.
pub(in crate::transcendental) const ACC_SUB_TOTAL: f64 =
    exp::EXP_ACCURATE_TOTAL * AMP_ACC + neg_pow2(191);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ACC_SUB_BUDGET_HOLDS: () = assert!(ACC_SUB_TOTAL * SUM_SLACK <= exp::ACCURATE_TARGET);

/// The fast kernel's proven relative bound, whichever branch served: the
/// larger of the two branch totals. `tanh` amplifies this figure, not the
/// stated ε, so it is exported (as `exp` exports `EXP_FAST_TOTAL`).
pub(in crate::transcendental) const EXPM1_FAST_TOTAL: f64 = if SMALL_TOTAL > REDUCED_TOTAL {
    SMALL_TOTAL
} else {
    REDUCED_TOTAL
};

/// `expm1_wide`'s proven relative bound, whichever branch served: the larger
/// of the two accurate branch totals (about 2⁻¹⁷⁶·⁸, from the subtraction
/// branch), not the 2⁻¹⁶⁷ target. `tanh`'s accurate budget starts from it.
pub(in crate::transcendental) const EXPM1_WIDE_TOTAL: f64 = if ACC_DIRECT_TOTAL > ACC_SUB_TOTAL {
    ACC_DIRECT_TOTAL
} else {
    ACC_SUB_TOTAL
};

/// `eˣ − 1`.
#[must_use]
pub const fn expm1(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN
    }
    if abs == 0x7FF0_0000_0000_0000 {
        return if bits >> 63 == 1 { -1.0 } else { f64::INFINITY }; // -inf -> -1, +inf -> +inf
    }
    if abs < t::X_TINY_M1.to_bits() {
        return x; // |x| < threshold: e^x - 1 rounds to x (keeps +-0)
    }
    if x > t::X_OVF {
        return f64::INFINITY;
    }
    if x < t::X_M1 {
        return -1.0;
    }
    if let Some(d) = expm1_fast(x) {
        return d;
    }
    expm1_accurate(x)
}

/// The fast path.
#[inline]
const fn expm1_fast(x: f64) -> Option<f64> {
    match expm1_fast_dd(x) {
        Some(em1) => round_dd(em1, EXPM1_FAST_REL),
        None => None,
    }
}

/// The fast kernel: eˣ − 1 as a double-double, within `EXPM1_FAST_TOTAL`
/// relative, before any rounding test. `None` only at the overflow edge
/// (2ᵐ with m ≥ 1024, x above about 709.08). Shared with `tanh`, whose
/// quotient needs the value and the bound, not the rounded double.
/// Callers inherit the reduction's precondition |k| < 2¹⁸ (`exp::reduce_k`);
/// `expm1` itself stays within |k| ≤ 131072, and `tanh` calls at 2|x| < 38.2,
/// so |k| < 7100.
#[inline]
pub(in crate::transcendental) const fn expm1_fast_dd(x: f64) -> Option<Dd> {
    if x <= -SMALL || x >= SMALL {
        return expm1_reduced_dd(x);
    }
    Some(expm1_small_dd(x))
}

/// The small branch's series for |x| ≤ 2⁻⁹, within `SMALL_TOTAL` relative:
/// x + x²/2 + x³·(1/6 + x/24 + x²/120 + x³/720), the leading two terms in
/// double-double. Shared with `exp2m1` and `exp10m1`, which call it on the
/// high part of their t0 = x·ln B down to |t0| ≈ 2⁻⁹⁶¹ (their files
/// re-derive the underflow terms below `expm1`'s own range).
#[inline]
pub(in crate::transcendental) const fn expm1_small_dd(x: f64) -> Dd {
    // |x| < 2^-9: x + x^2/2 + x^3*(1/6 + x/24 + x^2/120 + x^3/720).
    let tail = t::EXP_FAST[0] + x * (t::EXP_FAST[1] + x * (t::EXP_FAST[2] + x * t::EXP_FAST[3]));
    let (sq, sq_e) = crate::arith::eft::two_product(x, x);
    let half_sq = Dd {
        hi: 0.5 * sq,
        lo: 0.5 * sq_e,
    }; // exact: scaling by 1/2
    let cube = x * x * x;
    Dd::from_f64(x).add(half_sq).add_f64(cube * tail)
}

/// The fast kernel for |x| ≥ 2⁻⁹, through the shared `exp` reduction.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "x, k, j, m, r: the reduction's published notation"
)]
const fn expm1_reduced_dd(x: f64) -> Option<Dd> {
    let k = exp::reduce_k(x);
    let kf = k as f64;
    let j = (k & 127) as usize;
    let m = ((k - j as i64) / 128) as i32;
    if m >= 1024 {
        return None;
    }
    let r = exp::reduced_arg(x, kf);
    let er = exp::exp_reduced_series(r);
    Some(scaled_minus_one(j, m, er))
}

/// 2ᵐ·2^(j/128)·eʳ − 1 in double-double, from the reduced exponential eʳ:
/// the table product, the exact scaling by 2ᵐ, and the subtraction of 1,
/// whose cancellation the callers' budgets carry (`REDUCED_SUB` and the
/// amplification). Shared with `exp2m1` and `exp10m1` (their eᵗ comes
/// from `exp2`'s or `exp10`'s reduction). Requires m ≤ 1023, so 2ᵐ is a
/// normal power of two and the product stays finite.
#[inline]
pub(in crate::transcendental) const fn scaled_minus_one(j: usize, m: i32, er: Dd) -> Dd {
    let (th, tl) = t::EXP2_J_DD[j];
    let mant = Dd { hi: th, lo: tl }.mul(er).scale(exp::pow2(m));
    mant.add_f64(-1.0)
}

/// The accurate path: the 192-bit value, rounded once.
#[inline]
const fn expm1_accurate(x: f64) -> f64 {
    expm1_wide(x).to_f64()
}

/// eˣ − 1 in the 192-bit number, before the final rounding, within
/// `EXPM1_WIDE_TOTAL` relative. Shared with `tanh`'s accurate path.
#[inline]
pub(in crate::transcendental) const fn expm1_wide(x: f64) -> Wide {
    // For |x| < 2^-5 the subtraction exp_wide − 1 would lose relative
    // precision, so sum e^x − 1 = sum_{i>=1} x^i/i! directly (degree 22;
    // ACC_DIRECT_TOTAL). For larger |x| the cancellation in exp_wide − 1
    // costs at most AMP_ACC (ACC_SUB_TOTAL).
    let abs = x.to_bits() & 0x7FFF_FFFF_FFFF_FFFF;
    if abs < CROSSOVER {
        return expm1_series_wide(Wide::from_f64(x));
    }
    minus_one_wide(exp::exp_wide(x))
}

/// The direct series eʳ − 1 = Σ_{i≥1} rⁱ/i! to degree 22 in the 192-bit
/// number, for |r| < 2⁻⁵: within `ACC_DIRECT_TOTAL` relative of the exact
/// eʳ − 1 at the given r (the claim and Horner's count hold for any r on
/// the interval, not only a double). Shared with `exp2m1` and `exp10m1`,
/// whose r is t = x·ln B at 192 bits.
#[inline]
pub(in crate::transcendental) const fn expm1_series_wide(r: Wide) -> Wide {
    let mut acc = t::INV_FACT[22];
    let mut i = 22;
    while i > 1 {
        i -= 1;
        acc = acc.mul(r).add(t::INV_FACT[i]);
    }
    acc.mul(r)
}

/// w − 1 in the 192-bit number: one subtraction, truncating by at most
/// 2⁻¹⁹¹ of the result. The cancellation where w is near 1 is the callers'
/// amplification factor. Shared with `exp2m1` and `exp10m1`.
#[inline]
pub(in crate::transcendental) const fn minus_one_wide(w: Wide) -> Wide {
    w.sub(Wide::from_f64(1.0))
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{expm1_accurate, expm1_wide};
    use crate::arith::wide::Wide;

    /// The accurate path keeps relative precision for tiny results, the
    /// property its direct series exists for. Far below the tiny threshold
    /// (the function itself never reaches the path there, but the private
    /// path is total), the cubic term x³/6 is about 2⁻²⁰⁰·⁶ at |x| = 2⁻⁶⁶:
    /// below the 2⁻¹⁹¹ absolute truncation of any form that passes through
    /// eˣ near 1, but some 56 bits deep in the series' 192-bit relative
    /// precision. So (v − x − x²/2)/x³ must come out at 1/6 + x/24 + …, to
    /// far better than the 2⁻²⁰ asked here. The subtractions are exact
    /// (v and x share their leading bits; x²/2 is a power of two times a
    /// short significand).
    #[test]
    fn expm1_accurate_path_keeps_relative_precision_far_below_the_threshold() {
        for x in [
            f64::from_bits((1023_u64 - 66) << 52),
            -f64::from_bits((1023_u64 - 66) << 52),
            1.5 * f64::from_bits((1023_u64 - 70) << 52),
        ] {
            let v = expm1_wide(x);
            let xw = Wide::from_f64(x);
            let mut half_sq = xw.mul(xw);
            half_sq.exp -= 1;
            let d = v.sub(xw).sub(half_sq).to_f64();
            let cube = x * x * x; // exact: x is a short significand times a power of two
            let ratio = d / cube;
            let want = 1.0 / 6.0 + x / 24.0;
            let err = if ratio > want {
                ratio - want
            } else {
                want - ratio
            };
            assert!(
                err < f64::from_bits((1023_u64 - 20) << 52),
                "expm1_wide({x:e}): cubic coefficient {ratio:e}, want {want:e}"
            );
        }
    }

    /// The hardest published case inside the worst-case domain and the two
    /// tiny-threshold doubles, through the accurate path alone: the first
    /// exercises the shared `exp_wide` branch, the others the direct series
    /// branch that keeps relative precision near zero.
    #[test]
    fn expm1_accurate_path_alone_decides_the_hard_cases() {
        let cases: [(u64, u64); 4] = [
            (0xBCE8_0000_0000_0003, 0xBCE7_FFFF_FFFF_FFFA), // run 96 (series branch)
            (0x3CA6_A09E_667F_3BCD, 0x3CA6_A09E_667F_3BCE), // +threshold: one ulp up
            (0xBCA6_A09E_667F_3BCD, 0xBCA6_A09E_667F_3BCC), // -threshold: one ulp toward zero
            (0x4086_2E42_FEFA_39EF, 0x7FEF_FFFF_FFFF_FF2A), // the largest finite result (exp_wide branch)
        ];
        for (x, want) in cases {
            let got = expm1_accurate(f64::from_bits(x)).to_bits();
            assert_eq!(got, want, "accurate path at {x:#018X}");
        }
    }
}
