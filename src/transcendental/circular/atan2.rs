// src/transcendental/circular/atan2.rs

//! The two-argument arctangent, in the `empirical` tier: correctly rounded
//! on every known hard case, with an estimated chance below 2⁻¹⁰⁰ that any
//! input is misrounded. The claim is an estimate, never a proof; the
//! regimes and cases listed under "What is proven" are proven.
//!
//! # Method (Ziv's two steps on the pair)
//!
//! The definition is IEEE 754-2019 section 9.2.1 (the atan2 operation and
//! its case table, p. 61), with N3220 F.10.1.4 (p. 519) where IEEE is
//! silent; the result lies in [−π, π]. The computation runs on a = |y| and
//! b = |x|, giving the first-quadrant angle θ = atan(a/b) in [0, π/2]; the
//! result is θ for x > 0 or π − θ for x < 0, and the sign of y is applied
//! exactly at the end, so atan2(−y, x) = −atan2(y, x) bit for bit.
//!
//! **Scaling.** With d the difference of the arguments' binary exponents,
//! the general path below runs only for −54 ≤ d ≤ 53 when x > 0 and
//! −52 ≤ d ≤ 55 when x < 0; everything outside is a closed regime (see
//! "Regimes closed analytically"). Inside, both operands are scaled by the
//! same power of two so that max(a, b) lies in [1, 2). The scaling is
//! exact: the larger operand becomes normal in [1, 2) and the smaller
//! stays at least 2⁻⁵⁶, far above the subnormal range, and the ratio is
//! unchanged.
//!
//! **Reduction.** `atan`'s table of 65 points cⱼ = j/64 and the pair form
//! of the addition formula. No ratio enters the value: a rough quotient
//! only picks the row, and the branch test compares a and b directly, so
//! a ≤ b decides the |t| ≤ 1 branches exactly. For t = a/b:
//!
//! | Branch | Index | u | θ |
//! |---|---|---|---|
//! | a ≤ b, j = 0 (t ≤ 1/128) | j = roundeven(64·fl(a/b)) | a/b, by division | atan u |
//! | a ≤ b, j ≥ 1 | as above | (a − cⱼ·b)/(b + cⱼ·a) | Aⱼ + atan u |
//! | a > b, j ≥ 1 | j = roundeven(64·fl(b/a)) | (b − cⱼ·a)/(a + cⱼ·b) | Bⱼ − atan u |
//! | a > b, j = 0 (t ≥ 128 about) | as above | b/a, by division | π/2 − atan u |
//!
//! with Aⱼ = atan cⱼ and Bⱼ = π/2 − atan cⱼ from `atan`'s generated
//! double-double table. The two inner rows are one formula with the
//! operands swapped, so both are computed by one reduction on (n, m) =
//! (a, b) or (b, a): u = (n − cⱼ·m)/(m + cⱼ·n).
//!
//! **Exact operands.** cⱼ·m = p + e exactly by `two_product`. n − p is
//! exact by Sterbenz's lemma: j ≥ 1 requires the rounded quotient
//! q = fl(n/m) to lie in (cⱼ − 2⁻⁷, cⱼ + 2⁻⁷], so t = n/m obeys
//! |t − cⱼ| < 2⁻⁷ + 2⁻⁵³·t (q rounds t once), and p = fl(cⱼ·m) satisfies
//! p/n = (cⱼ/t)·(1 + δ) with |δ| ≤ 2⁻⁵³. For j = 1 this gives p/n in
//! [2/3·(1 − 2⁻⁵²), 2·(1 − 2⁻⁵³)·(1 + 2⁻⁵³)] ⊂ [1/2, 2] (the upper end is
//! strict because q > 1/128 forces t > 1/128·(1 + 2⁻⁵³)); for j ≥ 2,
//! cⱼ ≥ 1/32 and |t − cⱼ| < 2⁻⁷ + 2⁻⁵³·t keep cⱼ/t within [4/5, 4/3].
//! Then `two_sum`(n − p, −e) is exact, so the numerator pair is exactly
//! n − cⱼ·m. The denominator m + cⱼ·n = m + p′ + e′ is three exact terms;
//! the fast path renormalizes `two_sum`(m, p′) and rounds t″ + e′ once,
//! a relative error at most 2⁻¹⁰⁵ (`DENOM_ROUND`); the accurate path forms
//! it exactly in the 320-bit number.
//!
//! **|u| ≤ `R_U` = 2⁻⁷ + 2⁻²⁰ on every branch**, as for `atan`: j ≥ 1
//! gives |u| = |t − cⱼ|/(1 + cⱼ·t) < 2⁻⁷ + 2⁻⁵²; j = 0 on either side
//! gives a ratio at most 2⁻⁷·(1 + 2⁻⁵³). A self-check asserts the bound at
//! every row midpoint and every j = 0 start.
//!
//! **No cancellation in the combination.** For x > 0 this is `atan`'s
//! argument: Aⱼ ≥ atan(1/64) and Bⱼ ≥ π/4, so |u|/|θ| ≤ 1 + 2⁻¹⁰ and
//! (|table| + |atan u|)/|θ| ≤ 3. For x < 0 the generated tables give
//! π − Aⱼ and π/2 + Aⱼ (= π − Bⱼ) directly, so the value is
//! (π − Aⱼ) − atan u, (π/2 + Aⱼ) + atan u, π − atan u, or π/2 + atan u,
//! each at least π/2 − `R_U`: no subtraction from π happens at run time,
//! and both ratios above are smaller still.
//!
//! **Fast path.** u by the double-double division (16u² relative), atan u
//! by `atan`'s fast polynomial uₕ + (uₗ − uₗ·z + uₕ·z·P(z)) under its
//! proven claim `atan_fast`, the double-double table entry for the
//! quadrant, and the exact rounding test with ε = 2⁻⁶³. Every general-path
//! result is at least 2⁻⁵⁷, so the test's normal-result assumption holds.
//!
//! **Accurate path.** The same index and the same operands, formed exactly
//! in the 320-bit number ([`crate::arith::wide320`]); u by its division (2⁻³¹⁴);
//! atan u by the 320-bit odd series to u⁴⁵ under the machine-checked claim
//! `atan_accurate_320`; the 320-bit table entry; one rounding. The budget
//! below stays under 2⁻²⁹⁰.
//!
//! # The correct-rounding claim
//!
//! **What is proven.** Every special value; the four regimes below; the
//! fast path's bound and rounding test; the accurate path's budget; and
//! every input whose ratio y/x is exactly a double r with x > 0. There the
//! value is atan r, whose hard cases are known completely: the complete
//! search behind `atan`'s proof finds at most 72 identical bits after the
//! rounding bit, far inside the 290 − 54 = 236 bits the accurate path
//! resolves, and the analytic regimes cover the rest. The result agrees
//! bit for bit with `atan` there.
//!
//! **The estimate.** The published hard-case data for the pair domain,
//! CORE-MATH's `atan2.wc` worst-case data file (commit `6a93eafd`), carries
//! no completeness statement, so outside the proven cases the claim rests on
//! an assumption: past the rounding bit, the bits of the exact result
//! behave like random bits. With at most 2¹²⁸ input pairs and a budget
//! below 2⁻²⁹⁰, the accurate path resolves at least 236 bits past the
//! rounding bit, so about 2¹²⁸⁻²³⁶ = 2⁻¹⁰⁸ inputs are expected to exceed
//! it, below 2⁻¹⁰⁰. This is an estimate, never a proof. The deepest known
//! case has 151 identical bits after the rounding bit, resolved with 85
//! bits to spare; a named check keeps the budget inside the deepest case.
//! No exact cases and no ties exist outside the special values: the
//! arctangent of a nonzero rational is transcendental, and so are π minus
//! it and π/2 plus it (Lindemann; Handbook of Floating-Point Arithmetic,
//! Muller et al., 2010, section 12.4.1, pp. 429-430).
//!
//! # Regimes closed analytically
//!
//! Each threshold is a conservative bound on d, so each argument holds
//! with margin at every input it admits; the inputs between a regime's
//! edge and the general path's limit go through the general path. The gap
//! constants γ = π − RN(π) ≈ 1.2246·10⁻¹⁶ and γ′ = π/2 − RN(π/2) ≈
//! 6.123·10⁻¹⁷ are generated and oracle-checked; both are positive.
//!
//! - **Tiny ratio, x > 0 (d ≤ −55, so t = a/b < 2⁻⁵⁴):** the result is t
//!   rounded to nearest with ties toward zero at the result's precision,
//!   subnormal included, decided by exact integer division of the
//!   significands. Proof: t − t³/3 < atan t < t. If t is a double, atan t
//!   lies within t³/3 of t, below half an ulp, so the result is t. If t is
//!   a midpoint of the result grid, atan t lies just below it, so the
//!   result is the lower neighbor (such midpoints exist only at subnormal
//!   precision: at full precision 2·A·2^s = B·(2q + 1) forces 2⁵³ to
//!   divide B, which no 53-bit significand allows). Otherwise t = A·2ᵏ/B
//!   with 53-bit integer significands, and its distance to the nearest
//!   breakpoint is at least t/(B·m) > 2⁻¹⁰⁷·t (B < 2⁵³, the scaled
//!   breakpoint denominator m < 2⁵⁴), while t³/3 < 2⁻¹⁰⁹·t for t < 2⁻⁵⁴,
//!   so RN(atan t) = RN(t). On the subnormal grid the breakpoints are
//!   coarser and the margin larger. For t ≤ 2⁻¹⁰⁷⁶ every magnitude is
//!   below the smallest breakpoint 2⁻¹⁰⁷⁵, or ties at it toward zero, so
//!   the result is ±0.
//! - **Tiny ratio, x < 0 (d ≤ −53, t < 2⁻⁵²):** ±RN(π). The value π − t
//!   rounds down past RN(π) only for t > γ + 2⁻⁵² ≈ 3.44·10⁻¹⁶ > 2⁻⁵²,
//!   and never up, since π − t < π < RN(π) + 2⁻⁵¹·⁷. No tie: π − t is
//!   transcendental.
//! - **Large ratio, x > 0 (d ≥ 54, s = b/a < 2⁻⁵³):** ±RN(π/2). The value
//!   π/2 − s rounds below RN(π/2) only for s > γ′ + 2⁻⁵³ ≈ 1.72·10⁻¹⁶
//!   > 2⁻⁵³.
//! - **Large ratio, x < 0 (d ≥ 56, s < 2⁻⁵⁵):** ±RN(π/2). The value
//!   π/2 + s rounds above RN(π/2) only for s > 2⁻⁵³ − γ′ ≈ 4.98·10⁻¹⁷,
//!   while s < 2⁻⁵⁵ ≈ 2.78·10⁻¹⁷.
//!
//! A self-check verifies each inequality against the generated gap
//! constants.
//!
//! # Special values
//!
//! From IEEE 754-2019 section 9.2.1, then N3220 F.10.1.4: atan2(±0, x > 0)
//! and atan2(±0, +0) are ±0; atan2(±0, x < 0) and atan2(±0, −0) are
//! ±RN(π); atan2(±y, ±0) is ±RN(π/2) by the sign of y; atan2(±y, +∞) is
//! ±0 and atan2(±y, −∞) is ±RN(π) for finite y; atan2(±∞, x) is ±RN(π/2)
//! for finite x; atan2(±∞, +∞) is ±RN(π/4) and atan2(±∞, −∞) is ±RN(3π/4);
//! NaN in either argument gives the canonical NaN.

use super::atan_tables as tt;
use super::atan2_tables as t2;
use crate::arith::dd::Dd;
use crate::arith::eft::{two_product, two_sum};
use crate::arith::wide320::Wide320;
use crate::arith::ziv::round_dd;
use crate::primitives::bits::ldexp;
use crate::primitives::round::roundeven;
use crate::transcendental::exponential::exp::{SUM_SLACK, neg_pow2};

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms; every stated total has a named
// compile-time check. u = 2⁻⁵³. Terms marked "per |u|" are errors in
// atan u as multiples of |u|; the factor `U_OVER_RESULT` turns them into
// errors relative to the result.

/// The fast path's stated relative bound, the ε the rounding test uses.
const ATAN2_FAST_REL: f64 = neg_pow2(63);

/// The largest |u|/|result| over the branches: for x > 0 this is `atan`'s
/// 1 + 2⁻¹⁰ (worst at j = 1); for x < 0 the result is at least π/2 − `R_U`
/// and the ratio stays below 2⁻³.
const U_OVER_RESULT: f64 = 1.0 + neg_pow2(10);

/// The largest (|table| + |atan u|)/|result|: 3 for x > 0 (`atan`'s
/// argument); for x < 0 at most (π + `R_U`)/(π/2 − `R_U`) < 2.1.
const TABLE_OVER_RESULT: f64 = 3.0;

/// The fast polynomial's truncation and coefficient rounding, per |u|:
/// `atan`'s claim C over |u| ≤ `R_U` gives C·|u|/`R_U` (every power in the
/// majorant is at least 1).
const FAST_POLY: f64 = tt::ATAN_FAST_POLY_BOUND / tt::R_U;

/// The double-double division's bound, 16u² relative (`Dd::div`), per |u|
/// since |atan′| ≤ 1.
const DD_DIV: f64 = neg_pow2(102);

/// The fast denominator's one rounding (module doc, "Exact operands"):
/// a relative error at most 2⁻¹⁰⁵ in the denominator moves u by the same
/// relative amount, per |u|.
const DENOM_ROUND: f64 = neg_pow2(105);

/// The low word after its first-order correction, per |u|: `atan`'s
/// derivation applies unchanged (the polynomial and the pair are the
/// same), below 2⁻⁸⁰.
const FAST_LOW: f64 = neg_pow2(80);

/// The evaluation's roundings, per |u|: `atan`'s derivation applies
/// unchanged, stated as 2⁻⁶⁵.
const FAST_EVAL: f64 = neg_pow2(65);

/// The double-double table entries' error (2⁻¹⁰⁶ relative, the
/// generators' split) and the double-double addition's 4u², each relative
/// to the result after `TABLE_OVER_RESULT`.
const FAST_TABLE: f64 = neg_pow2(106);
/// See `FAST_TABLE`.
const DD_ADD: f64 = neg_pow2(104);

/// The fast result's relative error: the per-|u| terms scaled by
/// `U_OVER_RESULT`, the table and addition terms by `TABLE_OVER_RESULT`.
/// The factor 1 + 2⁻⁶⁰ covers evaluating the claim at |û| ≤ |u|·(1 + 2⁻¹⁰²)
/// and the products of small terms.
const ATAN2_FAST_TOTAL: f64 = ((FAST_POLY + DD_DIV + DENOM_ROUND + FAST_LOW + FAST_EVAL)
    * U_OVER_RESULT
    + (FAST_TABLE + DD_ADD) * TABLE_OVER_RESULT)
    * (1.0 + neg_pow2(60));
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ATAN2_FAST_BUDGET_HOLDS: () = assert!(ATAN2_FAST_TOTAL * SUM_SLACK <= ATAN2_FAST_REL);

/// The accurate path's stated relative bound, which the estimate cites.
const ATAN2_ACC_TARGET: f64 = neg_pow2(290);

/// The 320-bit series' truncation and coefficient rounding, per |u|: the
/// `atan_accurate_320` claim over |u| ≤ `R_U`, divided by `R_U`.
const ACC320_POLY: f64 = t2::ATAN2_ACC320_POLY_BOUND / tt::R_U;

/// The 320-bit division's bound, 2⁻³¹⁴ relative (`Wide320::div`), per |u|.
const W320_DIV: f64 = neg_pow2(314);

/// The series' evaluation, per |u|: z = u², the Horner steps and the final
/// product truncate by at most 2⁻³¹⁹ each; with |z| < 2⁻¹⁴ the inner
/// steps' errors are damped by powers of z, so the total stays under
/// 4·2⁻³¹⁹, stated as 2⁻³¹⁵.
const ACC320_EVAL: f64 = neg_pow2(315);

/// The 320-bit table entries (nearest, within 2⁻³¹⁹ relative, stated as
/// 2⁻³¹⁵) and the combining addition's truncation (2⁻³¹⁹ of the result,
/// stated as 2⁻³¹⁵).
const ACC320_TABLE: f64 = neg_pow2(315);
/// See `ACC320_TABLE`.
const W320_ADD: f64 = neg_pow2(315);

/// The accurate result's relative error before its one rounding.
const ATAN2_ACC_TOTAL: f64 = ((ACC320_POLY + W320_DIV + ACC320_EVAL) * U_OVER_RESULT
    + ACC320_TABLE * TABLE_OVER_RESULT
    + W320_ADD)
    * (1.0 + neg_pow2(100));
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ATAN2_ACC_BUDGET_HOLDS: () = assert!(ATAN2_ACC_TOTAL * SUM_SLACK <= ATAN2_ACC_TARGET);

/// The budget resolves the deepest known case: 151 identical bits after
/// the rounding bit need 2^−(54 + 151 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ATAN2_TARGET_COVERS_THE_DATA: () = assert!(ATAN2_ACC_TARGET <= neg_pow2(54 + 151 + 1));

// ===========================================================================
// The function
// ===========================================================================

/// The canonical quiet NaN.
const NAN: f64 = f64::from_bits(0x7FF8_0000_0000_0000);

/// The exponent mask's payload bits.
const ABS: u64 = 0x7FFF_FFFF_FFFF_FFFF;
/// The infinity bit pattern.
const INF: u64 = 0x7FF0_0000_0000_0000;

/// The two-argument arctangent, in radians, in [−π, π]: the angle of the
/// point (x, y), computed without forming y/x.
///
/// Correctly rounded on every known hard case. Correct rounding over the
/// whole domain is not proven: the chance that any input is misrounded is
/// estimated below 2⁻¹⁰⁰, on the assumption that the bits of the exact
/// result past the rounding bit behave like random bits. That figure is an
/// estimate, not a proof. Wherever y/x is exactly a double and x > 0, the
/// result is proven, and equals `atan(y/x)` bit for bit. The special values
/// follow IEEE 754-2019's case table for `atan2` (§9.2.1).
#[must_use]
pub const fn atan2(y: f64, x: f64) -> f64 {
    let (yb, xb) = (y.to_bits(), x.to_bits());
    let (ya, xa) = (yb & ABS, xb & ABS);
    if ya > INF || xa > INF {
        return NAN; // NaN in either argument -> canonical NaN
    }
    let yneg = yb >> 63 == 1;
    let xneg = xb >> 63 == 1;
    let v = if ya == 0 {
        if xneg { t2::RN_PI } else { 0.0 } // the sign of y keeps ±0
    } else if ya == INF {
        if xa == INF {
            if xneg { t2::RN_3PI_4 } else { t2::RN_PI_4 }
        } else {
            t2::RN_PI_2
        }
    } else if xa == 0 {
        t2::RN_PI_2
    } else if xa == INF {
        if xneg { t2::RN_PI } else { 0.0 }
    } else {
        finite(f64::from_bits(ya), f64::from_bits(xa), xneg)
    };
    if yneg { -v } else { v } // odd in y: negation is exact
}

/// atan2 on finite nonzero magnitudes: the regime dispatch on the exponent
/// difference d, then the general path (module doc, "Scaling").
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: a, b, d, j, and the scaling k"
)]
const fn finite(a: f64, b: f64, xneg: bool) -> f64 {
    let d = exponent(a) - exponent(b);
    if xneg {
        if d <= -53 {
            return t2::RN_PI; // π − t with t < 2⁻⁵² (module doc)
        }
        if d >= 56 {
            return t2::RN_PI_2; // π/2 + s with s < 2⁻⁵⁵
        }
    } else {
        if d <= -55 {
            return tiny_ratio(a, b); // the exact tiny-ratio rule
        }
        if d >= 54 {
            return t2::RN_PI_2; // π/2 − s with s < 2⁻⁵³
        }
    }
    let k = -exponent(if a >= b { a } else { b });
    let (sa, sb) = (ldexp(a, k), ldexp(b, k)); // exact: both stay normal
    let (j, recip) = index2(sa, sb);
    match atan2_fast(sa, sb, j, recip, xneg) {
        Some(v) => v,
        None => atan2_wide(sa, sb, j, recip, xneg).to_f64(),
    }
}

/// The floor base-2 exponent of a finite positive double, subnormals
/// included: the unbiased exponent field, or the subnormal's true exponent
/// from its significand's top set bit.
#[inline]
#[allow(
    clippy::cast_possible_wrap,
    clippy::cast_possible_truncation,
    reason = "the exponent field and a 52-bit leading-zero count are far \
              inside i32"
)]
const fn exponent(a: f64) -> i32 {
    let bits = a.to_bits();
    let raw = ((bits >> 52) & 0x7FF) as i32;
    if raw > 0 {
        raw - 1023
    } else {
        // The top set bit of the subnormal significand at position t has
        // value 2^(t − 1074).
        let t = 63 - (bits & 0x000F_FFFF_FFFF_FFFF).leading_zeros() as i32;
        t - 1074
    }
}

// ===========================================================================
// The tiny-ratio rule (x > 0, d ≤ −55)
// ===========================================================================

/// The result for x > 0 and t = a/b < 2⁻⁵⁴: t rounded to nearest with ties
/// toward zero at the result's precision, by exact integer division
/// (module doc, "Regimes closed analytically"). The sign of y is applied
/// by the caller.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::many_single_char_names,
    reason = "the quotient q is below 2^53, exact as a double, the shifts \
              are proven in range by the guard on e, and the names follow \
              the module doc"
)]
const fn tiny_ratio(a: f64, b: f64) -> f64 {
    let (ma, ea) = significand(a);
    let (mb, eb) = significand(b);
    let e = ea - eb; // t = (ma/mb)·2^e with ma/mb in (1/2, 2)
    if e <= -1077 {
        return 0.0; // t < 2⁻¹⁰⁷⁶: below or tied at the lowest breakpoint
    }
    // The result's exponent er and unit 2^uexp; t/2^uexp = ma·2^sh / mb.
    let er = if ma >= mb { e } else { e - 1 };
    let uexp = if er - 52 >= -1074 { er - 52 } else { -1074 };
    let sh = e - uexp; // in [-2, 53]: er ≤ e ≤ er + 1 and the guard above
    let (n, den) = if sh >= 0 {
        ((ma as u128) << sh, mb as u128)
    } else {
        (ma as u128, (mb as u128) << -sh)
    };
    let mut q = n / den;
    let r = n % den;
    if 2 * r > den {
        q += 1; // above the midpoint; a tie (2r = den) stays at q
    }
    ldexp(q as f64, uexp) // q ≤ 2⁵³: the cast and the scaling are exact
}

/// The integer significand in [2⁵², 2⁵³) and the floor exponent of a
/// finite positive double: a = m·2^(e − 52) exactly.
#[inline]
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::many_single_char_names,
    reason = "the leading-zero count of a nonzero 52-bit field is below 64, \
              and the names follow the module doc"
)]
const fn significand(a: f64) -> (u64, i32) {
    let bits = a.to_bits();
    let raw = ((bits >> 52) & 0x7FF) as i32;
    if raw > 0 {
        ((bits & 0x000F_FFFF_FFFF_FFFF) | 1 << 52, raw - 1023)
    } else {
        let m = bits & 0x000F_FFFF_FFFF_FFFF;
        let t = 63 - m.leading_zeros() as i32;
        ((m << (52 - t)), t - 1074)
    }
}

// ===========================================================================
// The reduction
// ===========================================================================

/// 2⁻⁶, the table spacing.
const STEP: f64 = 0.015_625;

/// The index j and whether the reciprocal rows apply (a > b). The rough
/// quotient is rounded once and scaled exactly; it only picks the row.
#[inline]
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "roundeven of a value in [0, 64] is an exact small integer"
)]
const fn index2(sa: f64, sb: f64) -> (usize, bool) {
    if sa <= sb {
        (roundeven((sa / sb) * 64.0) as usize, false)
    } else {
        (roundeven((sb / sa) * 64.0) as usize, true)
    }
}

/// cⱼ = j/64, exact.
#[inline]
#[allow(
    clippy::cast_precision_loss,
    reason = "j is at most 64, exact as a double"
)]
const fn point(j: usize) -> f64 {
    j as f64 * STEP
}

/// The reduced argument u = (n − cⱼ·m)/(m + cⱼ·n) as a double-double for
/// j ≥ 1, or the full quotient n/m for j = 0: the numerator is exact
/// (module doc, "Exact operands"), the denominator rounds once
/// (`DENOM_ROUND`), and the division adds 16u².
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: n, m, c, u, and the pairs p + e, s + t"
)]
const fn reduced2_dd(n: f64, m: f64, j: usize) -> Dd {
    if j == 0 {
        return Dd::from_f64(n).div(Dd::from_f64(m));
    }
    let c = point(j);
    let (p, e) = two_product(c, m);
    let h = n - p; // exact: Sterbenz (module doc)
    let (nh, nl) = two_sum(h, -e);
    if nh == 0.0 {
        return Dd::from_f64(0.0); // n = cⱼ·m exactly
    }
    let (p2, e2) = two_product(c, n);
    let (s, t) = two_sum(m, p2);
    let den = Dd::from_pair(s, t + e2); // one rounding: DENOM_ROUND
    Dd::from_pair(nh, nl).div(den)
}

/// The same operands in the 320-bit number, formed exactly: cⱼ·m has at
/// most 59 significant bits, and the sum and difference span fewer than
/// 320 bits, so no operation here truncates. The division is the only
/// inexact step (2⁻³¹⁴).
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: n, m, c, u"
)]
const fn reduced2_w320(n: f64, m: f64, j: usize) -> Wide320 {
    let wn = Wide320::from_f64(n);
    let wm = Wide320::from_f64(m);
    if j == 0 {
        return wn.div(wm);
    }
    let c = Wide320::from_f64(point(j));
    let num = wn.sub(c.mul(wm));
    if num.is_zero() {
        return num;
    }
    num.div(wm.add(c.mul(wn)))
}

// ===========================================================================
// The two paths
// ===========================================================================

/// atan u for |u| ≤ `R_U` as a double-double: uₕ + (uₗ − uₗ·z + uₕ·z·P(z)),
/// the polynomial of `atan`'s `atan_fast` claim, with its coefficients
/// from the generated table.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: u, z, and the polynomial value q"
)]
const fn atan2_poly(u: Dd) -> Dd {
    let c = &tt::ATAN_FAST;
    let uh = u.hi;
    let ul = u.lo;
    let z = uh * uh;
    let q = c[0] + z * (c[1] + z * (c[2] + z * c[3]));
    let t = uh * (z * q);
    let low = ul + (t - ul * z);
    Dd::from_sum(uh, low)
}

/// The fast path: u, atan u, the quadrant's double-double table entry, and
/// the rounding test; `None` when the test is inconclusive.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: u, t, j, and the table pair"
)]
const fn atan2_fast(sa: f64, sb: f64, j: usize, recip: bool, xneg: bool) -> Option<f64> {
    let u = if recip {
        reduced2_dd(sb, sa, j)
    } else {
        reduced2_dd(sa, sb, j)
    };
    let t = atan2_poly(u);
    let m = Dd {
        hi: -t.hi,
        lo: -t.lo,
    };
    let v = if xneg {
        if recip {
            let (hi, lo) = t2::HALF_PI_PLUS_A[j];
            Dd::from_pair(hi, lo).add(t) // (π/2 + Aⱼ) + atan u; j = 0: π/2 + atan u
        } else {
            let (hi, lo) = t2::PI_MINUS_A[j];
            Dd::from_pair(hi, lo).add(m) // (π − Aⱼ) − atan u; j = 0: π − atan u
        }
    } else if recip {
        let row = tt::ATAN_TABLE[j];
        Dd::from_pair(row.2, row.3).add(m) // Bⱼ − atan u; j = 0: π/2 − atan u
    } else if j == 0 {
        t // atan u alone
    } else {
        let row = tt::ATAN_TABLE[j];
        Dd::from_pair(row.0, row.1).add(t) // Aⱼ + atan u
    };
    round_dd(v, ATAN2_FAST_REL)
}

/// atan u for |u| ≤ `R_U` in the 320-bit number: the odd series to u⁴⁵,
/// the polynomial of the `atan_accurate_320` claim, by Horner's rule in
/// z = u².
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: u, z, and the Horner sum s"
)]
const fn atan2_series(u: Wide320) -> Wide320 {
    if u.is_zero() {
        return u;
    }
    let w = &t2::ATAN2_SERIES_W320;
    let z = u.mul(u);
    let mut i = w.len() - 1;
    let mut s = w[i];
    while i > 0 {
        i -= 1;
        s = s.mul(z).add(w[i]);
    }
    u.mul(s)
}

/// The accurate path: the same index, exact operands, the 320-bit series,
/// and the quadrant's 320-bit table entry, within `ATAN2_ACC_TOTAL`
/// relative before the one rounding.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: u, t, j"
)]
pub(in crate::transcendental) const fn atan2_wide(
    sa: f64,
    sb: f64,
    j: usize,
    recip: bool,
    xneg: bool,
) -> Wide320 {
    let u = if recip {
        reduced2_w320(sb, sa, j)
    } else {
        reduced2_w320(sa, sb, j)
    };
    let t = atan2_series(u);
    if xneg {
        if recip {
            t2::ATAN2_HALF_PI_PLUS_A_W320[j].add(t)
        } else {
            t2::ATAN2_PI_MINUS_A_W320[j].sub(t)
        }
    } else if recip {
        t2::ATAN2_B_W320[j].sub(t)
    } else if j == 0 {
        t
    } else {
        t2::ATAN2_A_W320[j].add(t)
    }
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
#[allow(
    clippy::many_single_char_names,
    clippy::cast_sign_loss,
    clippy::cast_possible_truncation,
    reason = "the tests mirror the module doc's names, and every cast \
              builds a bit pattern from values proven in range"
)]
mod tests {
    use super::{
        ATAN2_ACC_TARGET, atan2, atan2_fast, atan2_wide, exponent, index2, reduced2_dd,
        reduced2_w320, tiny_ratio,
    };
    use crate::arith::wide320::Wide320;
    use crate::transcendental::circular::atan_tables as tt;
    use crate::transcendental::circular::atan2_tables as t2;

    /// The relative difference |a − b|/|b| is at most 2^−k.
    fn within(a: Wide320, b: Wide320, k: i32) -> bool {
        let d = a.sub(b);
        d.is_zero() || d.exp <= b.exp - k
    }

    fn next(x: f64) -> f64 {
        f64::from_bits(x.to_bits() + 1)
    }

    fn prev(x: f64) -> f64 {
        f64::from_bits(x.to_bits() - 1)
    }

    /// 2^k, subnormals included, through the crate's own `ldexp`.
    fn p2(k: i32) -> f64 {
        crate::primitives::bits::ldexp(1.0, k)
    }

    /// atan2 through the regime dispatch with the accurate path alone: as
    /// [`super::finite`], but skipping the fast path, so a fast-path error
    /// hidden by the rounding test cannot hide here.
    fn accurate_only(y: f64, x: f64) -> f64 {
        let (a, b) = (y.abs(), x.abs());
        let xneg = x.is_sign_negative();
        let d = exponent(a) - exponent(b);
        let v = if xneg && d <= -53 {
            t2::RN_PI
        } else if xneg && d >= 56 {
            t2::RN_PI_2
        } else if !xneg && d <= -55 {
            tiny_ratio(a, b)
        } else if !xneg && d >= 54 {
            t2::RN_PI_2
        } else {
            let k = -exponent(if a >= b { a } else { b });
            let (sa, sb) = (
                crate::primitives::bits::ldexp(a, k),
                crate::primitives::bits::ldexp(b, k),
            );
            let (j, recip) = index2(sa, sb);
            atan2_wide(sa, sb, j, recip, xneg).to_f64()
        };
        if y.is_sign_negative() { -v } else { v }
    }

    /// Every named case through the full function, and oddness in y on
    /// each: the generated expected results come from mpmath, re-decided
    /// by the oracle suites.
    #[test]
    fn atan2_named_cases_and_oddness() {
        assert!(t2::ATAN2_NAMED.len() >= 1900, "named-case floor");
        for &(y, x, want) in &t2::ATAN2_NAMED {
            let got = atan2(f64::from_bits(y), f64::from_bits(x)).to_bits();
            assert_eq!(got, want, "atan2({y:#018X}, {x:#018X})");
            let neg = atan2(f64::from_bits(y ^ (1 << 63)), f64::from_bits(x)).to_bits();
            assert_eq!(neg, want ^ (1 << 63), "oddness at ({y:#018X}, {x:#018X})");
        }
    }

    /// Every named case through the accurate path alone.
    #[test]
    fn atan2_accurate_path_alone_decides_the_named_cases() {
        for &(y, x, want) in &t2::ATAN2_NAMED {
            let got = accurate_only(f64::from_bits(y), f64::from_bits(x)).to_bits();
            assert_eq!(got, want, "accurate atan2({y:#018X}, {x:#018X})");
        }
    }

    /// The accurate path against eight reference values that come from no
    /// kernel of ours (mpmath at 600 bits, rounded to 320 bits), one per
    /// branch and sign of x, to 2⁻³⁰⁰ relative: within `ATAN2_ACC_TOTAL`
    /// (under 2⁻³⁰⁹) plus the reference's own 2⁻³²⁰ and the subtraction's
    /// truncation.
    #[test]
    fn atan2_accurate_path_matches_the_reference_values() {
        for &(y, x, want) in &t2::ATAN2_REFERENCE {
            let (a, b) = (f64::from_bits(y).abs(), f64::from_bits(x).abs());
            let xneg = f64::from_bits(x).is_sign_negative();
            let k = -exponent(if a >= b { a } else { b });
            let (sa, sb) = (
                crate::primitives::bits::ldexp(a, k),
                crate::primitives::bits::ldexp(b, k),
            );
            let (j, recip) = index2(sa, sb);
            let got = atan2_wide(sa, sb, j, recip, xneg);
            assert!(
                within(got, want, 300),
                "atan2 reference at ({y:#018X}, {x:#018X})"
            );
        }
    }

    /// |u| ≤ `R_U` at every row midpoint in ratio on both branches, at the
    /// j = 0 starts 1/128 and 128, and at 1, each ratio with its two
    /// neighbors, on both paths, with the second operand 1 and with a
    /// dense second operand.
    #[test]
    fn atan2_reduced_argument_stays_within_r_u() {
        let mut seams = [1.0_f64; 131];
        seams[1] = 1.0 / 128.0;
        seams[2] = 128.0;
        for j in 0..64_u32 {
            let m = (f64::from(j) + 0.5) / 64.0;
            seams[3 + 2 * j as usize] = m;
            seams[4 + 2 * j as usize] = 1.0 / m;
        }
        for &den in &[1.0_f64, 1.372_867_465_190_283] {
            for &s in &seams {
                for t in [prev(s), s, next(s)] {
                    let a = t * den; // the ratio moves by at most one rounding
                    let k = -exponent(if a >= den { a } else { den });
                    let (sa, sb) = (
                        crate::primitives::bits::ldexp(a, k),
                        crate::primitives::bits::ldexp(den, k),
                    );
                    let (j, recip) = index2(sa, sb);
                    assert!(j <= 64);
                    let (n, m) = if recip { (sb, sa) } else { (sa, sb) };
                    let u = reduced2_dd(n, m, j);
                    assert!(u.hi.abs() <= tt::R_U, "fast |u| at ratio {t:e} den {den:e}");
                    let w = reduced2_w320(n, m, j).to_f64();
                    assert!(
                        w.abs() <= tt::R_U,
                        "accurate |u| at ratio {t:e} den {den:e}"
                    );
                }
            }
        }
    }

    /// Over a deterministic spread of general-path pairs in every quadrant,
    /// the fast path agrees with the accurate path wherever it accepts,
    /// and it declines at most one in 32 (ε = 2⁻⁶³).
    #[test]
    fn atan2_fast_path_agrees_and_declines_rarely() {
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut step = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut declined = 0_u32;
        let total = 8192;
        for i in 0..total {
            // A ratio spread across the general path: exponent difference
            // in [-54, 53], dense significands.
            let da = (step() % 108) as i32 - 54;
            let a = f64::from_bits(((1023 + da) as u64) << 52 | (step() & 0xF_FFFF_FFFF_FFFF));
            let b = f64::from_bits(1023_u64 << 52 | (step() & 0xF_FFFF_FFFF_FFFF));
            let xneg = i % 2 == 0;
            if xneg && !(-52..=55).contains(&(exponent(a) - exponent(b))) {
                continue;
            }
            let k = -exponent(if a >= b { a } else { b });
            let (sa, sb) = (
                crate::primitives::bits::ldexp(a, k),
                crate::primitives::bits::ldexp(b, k),
            );
            let (j, recip) = index2(sa, sb);
            let want = atan2_wide(sa, sb, j, recip, xneg).to_f64();
            match atan2_fast(sa, sb, j, recip, xneg) {
                Some(v) => assert_eq!(
                    v.to_bits(),
                    want.to_bits(),
                    "fast atan2 at ({:#018X}, {:#018X}) xneg {xneg}",
                    a.to_bits(),
                    b.to_bits()
                ),
                None => declined += 1,
            }
        }
        assert!(declined * 32 <= total, "declined {declined} of {total}");
    }

    /// The tiny rule's ties go toward zero, its exact ratios return the
    /// ratio, and deep underflow returns zero, normal and subnormal.
    #[test]
    fn atan2_tiny_rule_ties_exact_doubles_and_underflow() {
        // Ties at odd multiples of 2^-1075: toward zero.
        let t3 = 3.0 * p2(-1070);
        assert_eq!(
            tiny_ratio(t3, 32.0).to_bits(),
            1,
            "3*2^-1075 ties down to 2^-1074"
        );
        let t5 = 5.0 * p2(-1070);
        assert_eq!(
            tiny_ratio(t5, 32.0).to_bits(),
            2,
            "5*2^-1075 ties down to 2^-1073"
        );
        // Exact ratios: b a power of two, the result is the ratio itself.
        let a = f64::from_bits(0x39B1_2345_6789_ABCD);
        let want = a * p2(30);
        assert_eq!(tiny_ratio(a, p2(-30)).to_bits(), want.to_bits());
        let s = f64::from_bits(0x0000_0000_0000_0455);
        let want_s = s * p2(10); // exact: shifts up within the subnormal grid
        assert_eq!(tiny_ratio(s, p2(-10)).to_bits(), want_s.to_bits());
        // Deep underflow: below or tied at the lowest breakpoint.
        assert_eq!(tiny_ratio(f64::from_bits(1), 4.0).to_bits(), 0);
        assert_eq!(
            tiny_ratio(f64::from_bits(1), 2.0).to_bits(),
            0,
            "the tie at zero"
        );
        // Just above the lowest breakpoint: the smallest subnormal.
        assert_eq!(tiny_ratio(3.0 * f64::from_bits(2), 4.0).to_bits(), 1);
        // The full function applies the sign of y exactly, zero included.
        assert_eq!(atan2(-f64::from_bits(1), 4.0).to_bits(), 1 << 63, "-0 out");
    }

    /// The section 6 inequalities against the generated gap constants, and
    /// the tiny rule's margin at its own edge.
    #[test]
    fn atan2_regime_inequalities_hold() {
        let (g, g2) = (t2::GAP_PI, t2::GAP_PI_2);
        assert!(g > 0.0 && g2 > 0.0, "RN(pi) and RN(pi/2) round down");
        // pi < RN(pi) + half ulp and pi/2 < RN(pi/2) + half ulp.
        assert!(g < p2(-52) && g2 < p2(-53));
        // Tiny, x < 0: rounding down needs t > g + 2^-52, while t < 2^-52.
        assert!(p2(-52) < g + p2(-52));
        // Large, x > 0: rounding down needs s > g2 + 2^-53, while s < 2^-53.
        assert!(p2(-53) < g2 + p2(-53));
        // Large, x < 0: rounding up needs s > 2^-53 - g2, while s < 2^-55.
        assert!(p2(-55) < p2(-53) - g2);
        // Tiny, x > 0: t^2/3 < 2^-107 for t < 2^-54, against the 2^-107
        // breakpoint-distance floor.
        assert!(p2(-108) / 3.0 < p2(-107));
        // The budget the estimate cites.
        assert!(ATAN2_ACC_TARGET <= p2(-290));
    }

    /// The j = 0 table rows are pi and pi/2 at both widths, and the
    /// 320-bit B₀ equals the 320-bit pi/2 + A₀.
    #[test]
    fn atan2_j0_rows_are_pi_and_half_pi() {
        assert_eq!(t2::PI_MINUS_A[0].0.to_bits(), t2::RN_PI.to_bits());
        assert_eq!(t2::PI_MINUS_A[0].1.to_bits(), t2::GAP_PI.to_bits());
        assert_eq!(t2::HALF_PI_PLUS_A[0].0.to_bits(), t2::RN_PI_2.to_bits());
        assert_eq!(t2::HALF_PI_PLUS_A[0].1.to_bits(), t2::GAP_PI_2.to_bits());
        assert!(t2::ATAN2_A_W320[0].is_zero());
        assert!(
            t2::ATAN2_B_W320[0]
                .sub(t2::ATAN2_HALF_PI_PLUS_A_W320[0])
                .is_zero()
        );
    }
}
