// src/transcendental/exponential/exp2m1.rs

//! `exp2m1(x) = 2ˣ − 1`, correctly rounded over the whole domain, accurate
//! near zero where 2ˣ − 1 ≈ x·ln 2 and a naive `exp2(x) − 1` would lose
//! every significant bit.
//!
//! # Method (Ziv's two steps, on `expm1`'s and `exp2`'s kernels)
//!
//! With t = x·ln 2, 2ˣ − 1 = eᵗ − 1 (the exponent identity; `exp2m1` is
//! IEEE 754-2019 Table 9.1, p. 59). The fast path has two branches.
//!
//! - **Small, |x| ≤ `X_SMALL`** (the largest double with x·ln 2 < 2⁻⁹):
//!   t0 = x·ln 2 is formed as a double-double, `two_product` of x and ln 2's
//!   high word (exact, since |t0| ≥ 2⁻⁹⁶⁰·⁵³ stays above its 2⁻⁹⁶⁹ floor)
//!   plus x times the low word. `expm1`'s small series runs on t0's high
//!   part, whose magnitude is at most RN(`X_SMALL`·ln 2) ≤ 2⁻⁹, the radius
//!   its claim is proven over. The low part adds
//!   expm1(t₀ₕ + t₀ₗ) − expm1(t₀ₕ) = e^t₀ₕ·(e^t₀ₗ − 1), formed as
//!   t₀ₗ + t₀ₗ·s with s the series' high part, since e^t₀ₕ = 1 + expm1(t₀ₕ).
//! - **Reduced, |x| > `X_SMALL`:** `exp2`'s exact reduction gives
//!   2ˣ = 2ᵐ·2^(j/128)·eᵗ with |t| < 711/2¹⁸, and the value 2ᵐ·2^(j/128)·eᵗ − 1
//!   is formed in double-double exactly as `expm1` forms it, so the
//!   cancellation where 2ˣ is near 1 costs at most the amplification
//!   eᵀ/|eᵀ − 1| < 513 at |T| = |x·ln 2| > 2⁻⁹. For m ≥ 54 the 1 is a
//!   correction far below the result's ulp, carried by the same subtraction.
//!
//! The accurate path sums the series of eᵗ − 1 directly, to degree 22, at
//! t = x·ln 2 in the 192-bit number for |x| < 2⁻⁵ (so |t| < 2⁻⁵·ln 2, inside
//! the series claim's radius 2⁻⁵), keeping relative precision down to the
//! least subnormal x; otherwise it subtracts 1 from `exp2`'s 192-bit value,
//! at a cancellation of at most 47 (`AMP_ACC`). It rounds once, at subnormal
//! precision where the result is subnormal.
//!
//! # Correct rounding
//!
//! An accepted fast-path result is correctly rounded: its bound is
//! rigorous and the test exact. The accurate path is within 2⁻¹⁶⁷ relative
//! of 2ˣ − 1 (`EXP2M1_ACCURATE_TOTAL`). On each range below, every value is
//! farther than that from every breakpoint at the result's own precision,
//! since the stated *m* (identical bits after the rounding bit) is at most
//! 58, so the margin is at least 2^−(54 + 58 + 1), and the single rounding is
//! correct.
//!
//! - **[−54, −2⁻¹⁰⁶] ∪ [2⁻¹⁰⁶, 1024), x not an integer:** CORE-MATH's
//!   `exp2m1.wc` (commit `48b66d27`), lines 5414–5415: every input with at
//!   least 43 identical bits is listed; the deepest has 58.
//! - **2⁻¹⁰²¹ ≤ |x| < 2⁻¹⁰⁶:** the same file, lines 3578–3583: the hard
//!   cases there are those of [2⁻¹⁰²², 2⁻¹⁰²¹) scaled by powers of two, with
//!   threshold 43 and at most 52 identical bits.
//! - **2⁻¹⁰²² ≤ x < 2⁻¹⁰²¹:** lines 3578–3580, at most 52.
//! - **Positive subnormal results:** lines 2098–2101, at most 53 at the
//!   result's subnormal precision.
//! - **−2⁻¹⁰²¹ < x < 0, by odd symmetry.** Write g(x) = 2ˣ − 1. Then
//!   g(x) + g(−x) = g(x)²/2ˣ > 0, so for 0 < x < 2⁻¹⁰²¹, where
//!   g(x) < 2⁻¹⁰²¹, g(−x) = −g(x) + η with 0 < η < 2⁻²⁰⁴². Rounding to
//!   nearest is odd and the breakpoints at every precision, subnormal
//!   included, are symmetric about 0. Each positive g(x) here is backed by
//!   the two rows above, so it lies at least 2⁻⁵⁴ ulp, and so at least
//!   2⁻¹¹²⁸ in absolute terms, from every breakpoint; η is far smaller, so
//!   RN(g(−x)) = −RN(g(x)), and g(−x)'s run is g(x)'s, or one more at most,
//!   inside the accurate path's reach. Where g(−x) is subnormal and g(x) is
//!   not, g(x) lies in the [2⁻¹⁰²², 2⁻¹⁰²¹) row, and the subnormal grid and
//!   the lowest normal binade share their spacing, so the argument is
//!   unchanged. The general path handles negative x directly; the symmetry
//!   is part of the proof, not a code path.
//!
//! What the data leaves out is closed here:
//!
//! - **Overflow at 1024 exactly.** For x ≥ 1024, g(x) ≥ 2¹⁰²⁴ − 1, beyond the
//!   round-to-nearest overflow boundary (2 − 2⁻⁵³)·2¹⁰²³ (IEEE 754-2019
//!   §4.3.1). The largest double below 1024 gives
//!   2¹⁰²⁴·2^(−2⁻⁴³) − 1 < 2¹⁰²⁴·(1 − 2⁻⁴⁴), below that boundary, as for `exp2`.
//! - **Saturation at −54.** The doubles next to −1 are −1 and −1 + 2⁻⁵³, so
//!   −1 + 2ˣ rounds to −1 exactly when 2ˣ ≤ 2⁻⁵⁴. At x = −54 the value is
//!   the midpoint −1 + 2⁻⁵⁴, which rounds to the even neighbor −1; below,
//!   it is strictly inside.
//! - **Integer x in [−53, 1023]:** 2ˣ − 1 is rational, and 2ˣ is a double
//!   built from its exponent, so one IEEE subtraction 2ˣ − 1 rounds it
//!   correctly, ties to even included (IEEE 754-2019 §4.3.1). The values are
//!   exact for −53 ≤ x ≤ 53; **x = 54 is a tie**, 2⁵⁴ − 1 lying halfway
//!   between 2⁵⁴ − 2 and 2⁵⁴, and rounds to 2⁵⁴; from 55 up the result is
//!   2ˣ. For x ≥ 55, 2ˣ − 1 has a run of x − 54 identical bits, 969 at
//!   x = 1023, so the interception is part of the correctness argument, not
//!   only a speed-up. No other input gives a rational result: 2ˣ is
//!   irrational for every non-integer double. Such an x is p/q in lowest
//!   terms with q > 1; a rational r = 2ˣ would give rᵠ = 2ᵖ, so by unique
//!   factorization r = 2ᵐ with mq = p, which gcd(p, q) = 1 rules out.
//!
//! # The tiny band takes the accurate path
//!
//! Below `X_SCALE` = 2⁻⁹⁶⁰ every input goes to the accurate path: there the
//! fast path's exact product would fall under `two_product`'s floor. Every
//! subnormal result lies inside this band (it needs |x| < 2⁻¹⁰²²/ln 2), so
//! the fast path only ever rounds normal results, as Ziv's test assumes. At
//! the band's edge the result is at least 2⁻⁹⁶⁰·⁶, so the test's error term
//! rel·|hi| is at least 2⁻¹⁰²²·⁶: it rounds at most twice by 2⁻¹⁰⁷⁵ each,
//! under 2⁻⁵² of itself, which its 2⁻⁴⁰ inflation absorbs.
//!
//! # Special values
//!
//! `exp2m1(NaN)` is the canonical NaN; `exp2m1(±0) = ±0` (sign kept);
//! `exp2m1(+∞) = +∞`, `exp2m1(−∞) = −1` (N3220 F.10.3.5, p. 527); from 1024
//! up, `+∞`; at or below −54, `−1`.

#![allow(
    clippy::cast_possible_truncation,
    reason = "the one cast is the integer interception's n = x truncated, \
              with −54 < x < 1024 at that point"
)]

use super::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2, pow2};
use super::exp2::{EXP2_ACCURATE_TOTAL, EXP2_FAST_TOTAL, exp2_reduced_dd, exp2_wide};
use super::exp2_tables as t2;
use super::exp2m1_exp10m1_tables as t;
use super::expm1::{
    ACC_DIRECT_TOTAL, SMALL_TOTAL, expm1_series_wide, expm1_small_dd, minus_one_wide,
    scaled_minus_one,
};
use crate::arith::dd::Dd;
use crate::arith::eft::two_product;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;

/// The accurate path's switch, 2⁻⁵, as bits: below it the direct series
/// at t = x·ln 2, from it on `exp2`'s value minus 1.
const DIRECT: u64 = (1023_u64 - 5) << 52;

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms, each a rigorous bound derived in its
// doc comment; the polynomial terms are expm1's and exp's machine-checked
// claims, valid here because each argument lies inside their proven interval
// (t0's high part within 2^-9, exp2's reduced t within 711/2^18, the direct
// series' t within 2^-5). Each stated total is checked at compile time
// against the sum of its terms, scaled by SUM_SLACK as every budget in this
// tier is.

/// The fast path's stated relative bound, the ε the rounding test uses on
/// both branches: 2⁻⁶², as for `expm1`, whose cancellation it shares.
const EXP2M1_FAST_REL: f64 = neg_pow2(62);

/// Small branch: t0 against x·ln 2. The pair `LN2_HI` + `LN2_LO` is within
/// 2⁻¹⁰⁶ relative of ln 2; x·`LN2_LO` (at most 2⁻⁵³·|t|) rounds by under
/// 2⁻¹⁰⁶·|t| (it is at least 2⁻¹⁰¹⁴, normal); adding it to the exact error
/// term rounds by under 2⁻¹⁰⁵·|t|; the renormalization is exact. So
/// |δt| < 2⁻¹⁰³·|t|, which moves eᵗ − 1 by the relative factor
/// δt·eᵗ/(eᵗ − 1), at most |δt|/|t|·(1 + |t|): under 2⁻¹⁰²·⁹. Bounded by
/// 2⁻¹⁰².
const SMALL_T0: f64 = neg_pow2(102);

/// Small branch: the low part's term. e^t₀ₕ·(e^t₀ₗ − 1) is replaced by
/// t₀ₗ + t₀ₗ·s with s = RN(expm1(t₀ₕ)). With |t₀ₗ| ≤ 2⁻⁵³·|t₀ₕ| (the pair is
/// renormalized): s's own error (under 2⁻⁵²·|t₀ₕ|) times t₀ₗ, the dropped
/// e^t₀ₕ·(e^t₀ₗ − 1 − t₀ₗ) ≤ 1.01·t₀ₗ², and the two roundings (2⁻⁵³ of
/// values at most 1.01·|t₀ₗ|) sum to under 2⁻¹⁰⁴·⁹·|t₀ₕ|; the double-double
/// addition adds 4u² of operands within |t₀ₕ|·(1 + 2⁻⁹). Against
/// |eᵗ − 1| ≥ |t₀ₕ|·(1 − 2⁻¹⁰): under 2⁻¹⁰⁴·⁵, bounded by 2⁻¹⁰³.
const SMALL_LO: f64 = neg_pow2(103);

/// Small branch: underflow below `expm1`'s own range. Down to |t₀ₕ| ≈
/// 2⁻⁹⁶⁰·⁵³ the products of powers of t₀ₕ, the error term of t₀ₕ², the
/// halving of a subnormal square, and the low parts inside the double-double
/// additions can each round on the subnormal grid. At most 24 such roundings
/// occur, each adding under 2⁻¹⁰⁷⁵ absolute beyond the relative bounds of
/// `SMALL_TOTAL`, so under 2⁻¹⁰⁷⁰ in all, against a result of at least
/// 2⁻⁹⁶⁰·⁶: under 2⁻¹⁰⁹·⁴. Bounded by 2⁻¹⁰⁸.
const SMALL_UNDERFLOW: f64 = neg_pow2(108);

/// Small branch, total relative error: `expm1`'s small-series total (proven
/// for every |t₀ₕ| ≤ 2⁻⁹, relative) and the three terms above.
const EXP2M1_SMALL_TOTAL: f64 = SMALL_TOTAL + SMALL_T0 + SMALL_LO + SMALL_UNDERFLOW;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP2M1_SMALL_BUDGET_HOLDS: () = assert!(EXP2M1_SMALL_TOTAL * SUM_SLACK <= EXP2M1_FAST_REL);

/// Reduced branch: eᵀ/|eᵀ − 1| at |T| = |x·ln 2| > 2⁻⁹·(1 − 2⁻⁵²): it
/// decreases in |T| on each side, with 1/(1 − e^(−2⁻⁹)) = 512.5… at the
/// switch, so it stays below 513.
const AMP_FAST: f64 = 513.0;

/// Reduced branch: subtracting 1 from M = 2ᵐ·2^(j/128)·eᵗ in double-double
/// adds at most 2u²·(|M| + 1) absolute, and (|M| + 1)/|M − 1| ≤ 2·`AMP_FAST`,
/// so under 2u²·1026 < 2⁻⁹⁵·⁹ relative, bounded by 2⁻⁹⁴ (`expm1`'s
/// derivation; the scaling by 2ᵐ, m ≤ 1023, is exact).
const REDUCED_SUB: f64 = neg_pow2(94);

/// Reduced branch, total relative error: the mantissa's relative error
/// (`exp2`'s fast-path total, which includes the table product), amplified
/// by the cancellation, plus the subtraction.
const EXP2M1_REDUCED_TOTAL: f64 = EXP2_FAST_TOTAL * AMP_FAST + REDUCED_SUB;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP2M1_REDUCED_BUDGET_HOLDS: () =
    assert!(EXP2M1_REDUCED_TOTAL * SUM_SLACK <= EXP2M1_FAST_REL);

/// Accurate direct branch: t = x·(`LN2_WIDE`) truncates by at most 2⁻¹⁹¹
/// of t, and `LN2_WIDE` is within 2⁻¹⁹² relative of ln 2: |δt| < 2⁻¹⁹⁰·⁴·|t|,
/// moving eᵗ − 1 by at most |δt|/|t|·(1 + |t|): under 2⁻¹⁹⁰·³, bounded by
/// 2⁻¹⁸⁹. The series itself is `expm1`'s direct total at that t.
const ACC_T: f64 = neg_pow2(189);

/// Accurate direct branch, total relative error.
const EXP2M1_ACC_DIRECT_TOTAL: f64 = ACC_DIRECT_TOTAL + ACC_T;

/// eᵀ/|eᵀ − 1| on |x| ≥ 2⁻⁵, |T| ≥ 2⁻⁵·ln 2 = 0.02166…: decreasing in |T|
/// on each side, with 1/(1 − e^(−0.02166…)) = 46.67… at the switch.
const AMP_ACC: f64 = 47.0;

/// Accurate subtraction branch, total relative error: `exp2`'s accurate
/// total amplified by the cancellation, plus the subtraction's truncation
/// of 2⁻¹⁹¹ of the result.
const EXP2M1_ACC_SUB_TOTAL: f64 = EXP2_ACCURATE_TOTAL * AMP_ACC + neg_pow2(191);

/// The accurate path's relative error before its one rounding, whichever
/// branch served.
const EXP2M1_ACCURATE_TOTAL: f64 = if EXP2M1_ACC_DIRECT_TOTAL > EXP2M1_ACC_SUB_TOTAL {
    EXP2M1_ACC_DIRECT_TOTAL
} else {
    EXP2M1_ACC_SUB_TOTAL
};
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP2M1_ACCURATE_BUDGET_HOLDS: () =
    assert!(EXP2M1_ACCURATE_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for the data: the deepest run on any range is 58
/// (the general range), needing the value within 2^−(54 + 58 + 1); the
/// tiny ranges' 52 and 53 ask for less.
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP2M1_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 58 + 1));

/// `2ˣ − 1`.
#[must_use]
pub const fn exp2m1(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if abs == 0x7FF0_0000_0000_0000 {
        return if bits >> 63 == 1 { -1.0 } else { f64::INFINITY }; // -inf -> -1, +inf -> +inf
    }
    if abs == 0 {
        return x; // 2^±0 - 1 = ±0, sign kept
    }
    if x >= 1024.0 {
        return f64::INFINITY;
    }
    if x <= -54.0 {
        return -1.0; // 2^x <= 2^-54; -54 itself is the tie, to even (-1)
    }
    if let Some(v) = exp2m1_exact(bits, x) {
        return v;
    }
    // The tiny band, every subnormal result included, skips the fast path.
    if abs >= t::X_SCALE.to_bits()
        && let Some(d) = exp2m1_fast(x)
    {
        return d;
    }
    exp2m1_wide(x).to_f64()
}

/// The exact interception: `Some(RN(2ˣ − 1))` for integer x in [−53, 1023],
/// one IEEE subtraction of the exact double 2ˣ (module doc), else `None`.
/// Requires −54 < x < 1024 and x ≠ 0. The self-checks call this directly,
/// so a skipped interception is caught even where the general path agrees.
#[inline]
const fn exp2m1_exact(bits: u64, x: f64) -> Option<f64> {
    let n = x as i32; // truncation; the bits comparison keeps only integers
    if (n as f64).to_bits() != bits {
        return None;
    }
    Some(pow2(n) - 1.0)
}

/// The fast path: `Some` when the rounding test decides, else `None`.
#[inline]
const fn exp2m1_fast(x: f64) -> Option<f64> {
    match exp2m1_fast_dd(x) {
        Some(y) => round_dd(y, EXP2M1_FAST_REL),
        None => None,
    }
}

/// The fast kernel: 2ˣ − 1 as a double-double within `EXP2M1_FAST_REL`
/// relative, before the rounding test; `None` at the overflow edge
/// (m = 1024). Requires `X_SCALE` ≤ |x| < 1024 and x > −54.
#[inline]
const fn exp2m1_fast_dd(x: f64) -> Option<Dd> {
    let ax = if x < 0.0 { -x } else { x };
    if ax <= t::EXP2M1_X_SMALL {
        // t0 = x·ln 2 as a renormalized double-double (module doc).
        let (p, e) = two_product(x, t2::LN2_HI);
        let t0 = Dd::from_sum(p, e + x * t2::LN2_LO);
        let s = expm1_small_dd(t0.hi);
        return Some(s.add_f64(t0.lo + t0.lo * s.hi));
    }
    let (j, m, et) = exp2_reduced_dd(x);
    if m >= 1024 {
        return None; // the overflow edge: let the accurate path round it
    }
    Some(scaled_minus_one(j, m, et))
}

/// 2ˣ − 1 in the 192-bit number, before the final rounding, within
/// `EXP2M1_ACCURATE_TOTAL` relative.
#[inline]
pub(in crate::transcendental) const fn exp2m1_wide(x: f64) -> Wide {
    let abs = x.to_bits() & 0x7FFF_FFFF_FFFF_FFFF;
    if abs < DIRECT {
        return expm1_series_wide(Wide::from_f64(x).mul(t2::LN2_WIDE));
    }
    minus_one_wide(exp2_wide(x))
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::super::exp2::exp2_wide;
    use super::super::exp2_tables as t2;
    use super::super::exp2m1_exp10m1_tables as t;
    use super::super::expm1::{expm1_series_wide, minus_one_wide};
    use super::{exp2m1, exp2m1_exact, exp2m1_fast, exp2m1_fast_dd, exp2m1_wide};
    use crate::arith::wide::Wide;

    /// Every integer in [−53, 1023] is intercepted, and the interception
    /// agrees with the accurate kernel, which is exact at integers (its
    /// table entry is 1 and its series at t = 0 is 1); one ulp to either
    /// side is not intercepted. Both ties are named.
    #[test]
    fn exp2m1_exact_interceptions_agree_with_the_kernel() {
        for n in -53_i32..=1023 {
            if n == 0 {
                continue; // zero is a special value
            }
            let x = f64::from(n);
            let taken = exp2m1_exact(x.to_bits(), x).expect("intercepted");
            let kernel = exp2m1_wide(x).to_f64();
            assert_eq!(taken.to_bits(), kernel.to_bits(), "exp2m1_exact({n})");
            assert_eq!(exp2m1(x).to_bits(), kernel.to_bits(), "exp2m1({n})");
            for nb in [x.to_bits() + 1, x.to_bits() - 1] {
                let y = f64::from_bits(nb);
                if y <= -54.0 || y >= 1024.0 {
                    continue;
                }
                assert!(exp2m1_exact(nb, y).is_none(), "the neighbor {y} of {n}");
            }
        }
        // 2^54 - 1 is the midpoint of 2^54 - 2 and 2^54: to even, 2^54.
        assert_eq!(exp2m1(54.0).to_bits(), 0x4350_0000_0000_0000);
        // 2^53 - 1 is exact.
        assert_eq!(exp2m1(53.0).to_bits(), 0x433F_FFFF_FFFF_FFFF);
        // -54 is the saturation tie: -1 + 2^-54, to even, -1.
        assert_eq!(exp2m1(-54.0).to_bits(), (-1.0_f64).to_bits());
        assert_eq!(
            exp2m1(f64::from_bits((-54.0_f64).to_bits() - 1)).to_bits(),
            0xBFEF_FFFF_FFFF_FFFF
        );
    }

    /// The m = 1024 corner (x within 2⁻⁸ of 1024): the fast kernel declines,
    /// and the accurate path gives finite results right up to the largest
    /// double below 1024.
    #[test]
    fn exp2m1_overflow_corner_takes_the_accurate_path() {
        let top = f64::from_bits(1024.0_f64.to_bits() - 1);
        for x in [top, 1024.0 - 1.0 / 512.0, 1024.0 - 1.0 / 300.0] {
            assert!(exp2m1_fast_dd(x).is_none(), "fast kernel at {x}");
            let v = exp2m1(x);
            assert!(v.is_finite(), "exp2m1({x}) = {v}");
            assert_eq!(v.to_bits(), exp2m1_wide(x).to_f64().to_bits());
        }
        assert!(exp2m1(top) > f64::from_bits(0x7FEF_FFFF_FFFF_F000));
        assert_eq!(exp2m1(1024.0).to_bits(), f64::INFINITY.to_bits());
    }

    /// `X_SCALE`'s neighbors: from `X_SCALE` up the fast path, where it
    /// accepts, agrees with the accurate path; below it the public function
    /// is the accurate path's rounding.
    #[test]
    fn exp2m1_scale_band_seam_on_both_paths() {
        let b = t::X_SCALE.to_bits();
        for i in 0..=64_u64 {
            for xb in [b - i, b + i] {
                for x in [f64::from_bits(xb), -f64::from_bits(xb)] {
                    let want = exp2m1_wide(x).to_f64();
                    if x.abs() >= t::X_SCALE {
                        let got = exp2m1_fast(x).expect("the tiny band never declines");
                        assert_eq!(got.to_bits(), want.to_bits(), "fast at {x:e}");
                    }
                    assert_eq!(exp2m1(x).to_bits(), want.to_bits(), "exp2m1({x:e})");
                }
            }
        }
    }

    /// The small-branch switch: the 64 doubles on each side of `X_SMALL`,
    /// both signs, through the fast kernel (where it accepts) and the
    /// accurate path.
    #[test]
    fn exp2m1_small_branch_seam_agrees() {
        let b = t::EXP2M1_X_SMALL.to_bits();
        for i in 0..=64_u64 {
            for xb in [b - i, b + i] {
                for x in [f64::from_bits(xb), -f64::from_bits(xb)] {
                    let want = exp2m1_wide(x).to_f64();
                    if let Some(got) = exp2m1_fast(x) {
                        assert_eq!(got.to_bits(), want.to_bits(), "fast at {x:e}");
                    }
                    assert_eq!(exp2m1(x).to_bits(), want.to_bits(), "exp2m1({x:e})");
                }
            }
        }
    }

    /// The accurate path alone on the hardest named inputs of every range:
    /// the deepest general case, the tiny-range cases from both signs and
    /// several binades, and a subnormal result.
    #[test]
    fn exp2m1_accurate_path_alone_decides_the_hard_cases() {
        // (x, correctly rounded result), from the oracle; the comments give
        // the run of identical bits after the rounding bit.
        const HARD: [(u64, u64); 10] = [
            (0xBF73_918E_8608_BD5B, 0xBF6B_153B_F528_32F9), // 58, the general maximum
            (0x3E93_A6DE_04D8_D384, 0x3E8B_3E43_7CDB_56DE), // 58
            (0x0007_F839_D162_B07F, 0x0005_862D_4288_B3B0), // 53, a subnormal result
            (0x8007_F839_D162_B07F, 0x8005_862D_4288_B3B0), // its negation (odd symmetry)
            (0x0020_4F0B_79A8_F317, 0x0016_9BD7_523B_4E1F), // 52, 2^-1022 <= x < 2^-1021
            (0x8020_4F0B_79A8_F317, 0x8016_9BD7_523B_4E1F), // its negation
            (0x9C90_4F0B_79A8_F317, 0x9C86_9BD7_523B_4E1F), // 52, a middle binade, x < 0
            (0x3917_E8AD_7428_117D, 0x3910_9287_C79A_1B10), // 52
            (0xB94F_E0E7_458A_C1FC, 0xB946_18B5_0A22_CEC0), // 52
            (0x394F_FEC2_67B3_221E, 0x3946_2D66_DB21_862A), // 44
        ];
        for (x, want) in HARD {
            let got = exp2m1_wide(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "accurate path at {x:#018X}");
        }
    }

    /// The fast path against the accurate path wherever it accepts, on a
    /// seeded sample over the small branch, the cancellation zone, and the
    /// whole domain, and the decline fraction stays small (a loose
    /// ceiling; the per-band fractions are in the installation record).
    #[test]
    fn exp2m1_fast_path_agrees_with_the_accurate_path() {
        let mut state = 0x5EED_0000_0000_0057_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        let mut declined = 0_u32;
        let total = 49_152_u32;
        for i in 0..total {
            let r = next();
            #[allow(clippy::cast_precision_loss, reason = "a 53-bit draw converts exactly")]
            let u = (r >> 11) as f64 / 9_007_199_254_740_992.0;
            let x = match i % 3 {
                0 => {
                    // log-uniform over the small branch, both signs
                    #[allow(clippy::cast_possible_wrap, reason = "r % 950 < 2^10")]
                    let e = 960 - (r % 950) as i32;
                    let sign = if r & (1 << 20) == 0 { 1.0 } else { -1.0 };
                    sign * super::super::exp::pow2(-e) * (1.0 + u)
                }
                1 => (u - 0.5) * 0.25, // the cancellation zone
                _ => -54.0 + u * 1077.9,
            };
            if x.abs() < t::X_SCALE || x <= -54.0 || x >= 1024.0 {
                continue;
            }
            if exp2m1_exact(x.to_bits(), x).is_some() {
                continue;
            }
            match exp2m1_fast(x) {
                Some(got) => {
                    let want = exp2m1_wide(x).to_f64();
                    assert_eq!(got.to_bits(), want.to_bits(), "at {x:e}");
                }
                None => declined += 1,
            }
        }
        assert!(
            declined * 16 < total,
            "the fast path declined {declined} of {total}"
        );
    }

    /// The fraction of each band's inputs that the fast path declines, so
    /// that reach the accurate path, on a seeded sample of 16,384 per band:
    /// each stays under a ceiling of 1/128 (the measured figures, about 0.3%,
    /// are in the installation record).
    #[test]
    fn exp2m1_accurate_path_fraction_per_band() {
        let mut state = 0x5EED_0000_0000_0F57_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        // (name, kind, lo, hi): kind 1 tiny, 2 small, 3 the seam, 0 uniform.
        let bands: [(&str, u8, f64, f64); 7] = [
            ("tiny, 2^-960 to 2^-60", 1, 0.0, 0.0),
            ("small, 2^-60 to 2^-10", 2, 0.0, 0.0),
            ("the small-branch seam", 3, 0.0, 0.0),
            ("the cancellation zone, |x| < 0.25", 0, -0.25, 0.25),
            ("moderate, (-54, 64)", 0, -54.0, 64.0),
            ("near overflow, (1016, 1024)", 0, 1016.0, 1024.0),
            ("near -1, (-54, -40)", 0, -54.0, -40.0),
        ];
        for (band, kind, lo, hi) in bands {
            let n = 16_384_u32;
            let mut declined = 0_u32;
            for _ in 0..n {
                let r = next();
                #[allow(clippy::cast_precision_loss, reason = "a 53-bit draw converts exactly")]
                let u = (r >> 11) as f64 / 9_007_199_254_740_992.0;
                let sign = if r & 1 == 0 { 1.0 } else { -1.0 };
                #[allow(clippy::cast_possible_wrap, reason = "r % 900 < 2^10")]
                let x = if kind == 1 {
                    sign * super::super::exp::pow2(-60 - (r % 900) as i32) * (1.0 + u)
                } else if kind == 2 {
                    sign * super::super::exp::pow2(-10 - (r % 50) as i32) * (1.0 + u)
                } else if kind == 3 {
                    sign * t::EXP2M1_X_SMALL * (0.999 + 0.002 * u)
                } else {
                    lo + (hi - lo) * u
                };
                if exp2m1_exact(x.to_bits(), x).is_some() {
                    continue;
                }
                if exp2m1_fast(x).is_none() {
                    declined += 1;
                }
            }
            assert!(declined * 128 < n, "exp2m1: {band}: {declined} of {n}");
        }
    }

    /// Every input below `X_SCALE` takes the accurate path, subnormal results
    /// included: on 8,192 seeded inputs with magnitudes log-uniform from
    /// 2⁻¹⁰⁷⁴ to 2⁻¹⁰²⁰, both signs, the public function is the accurate
    /// path's rounding. (The fast path would round these on the subnormal
    /// grid from a product that has already lost its low word.)
    #[test]
    fn exp2m1_subnormal_results_take_the_accurate_path() {
        let mut state = 0x5EED_0000_0000_1057_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        for _ in 0..8_192 {
            let r = next();
            let e = r % 54; // the binade's top bit position, 2^-1074 up
            let mant = next() & ((1_u64 << e) - 1);
            let bits = if e < 52 {
                (1_u64 << e) | mant
            } else {
                // a normal input: exponent field e - 51, random significand
                ((e - 51) << 52) | (next() & 0x000F_FFFF_FFFF_FFFF)
            };
            let x = f64::from_bits(bits | ((r >> 63) << 63));
            assert_eq!(
                exp2m1(x).to_bits(),
                exp2m1_wide(x).to_f64().to_bits(),
                "exp2m1({x:e})"
            );
        }
    }

    /// The accurate path's two branches agree where both are valid: on
    /// 2⁻⁶ ≤ |x| < 2⁻⁵, just below the switch, the direct series at
    /// t = x·ln 2 and `exp2`'s value minus 1 differ by less than 2⁻¹⁷⁸
    /// relative (their bounds are 2⁻¹⁸¹·⁷⁸ and 2⁻¹⁸⁰·³³). The series' last
    /// terms matter here: dropping its two highest leaves an error near
    /// 2⁻¹⁷⁶ at the top of the range.
    #[test]
    fn exp2m1_accurate_branches_agree_below_the_switch() {
        let check = |x: f64| {
            for v in [x, -x] {
                let direct = expm1_series_wide(Wide::from_f64(v).mul(t2::LN2_WIDE));
                let sub = minus_one_wide(exp2_wide(v));
                let d = direct.sub(sub);
                assert!(
                    d.is_zero() || d.exp - sub.exp <= -179,
                    "at {v:e}: the branches differ by 2^{} relative",
                    d.exp - sub.exp
                );
            }
        };
        let top = (1023_u64 - 5) << 52;
        for below in [1_u64, 2, 1_000] {
            check(f64::from_bits(top - below));
        }
        let mut state = 0x5EED_0000_0000_2057_u64;
        for _ in 0..512 {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            let r = state.wrapping_mul(0x2545_F491_4F6C_DD1D);
            check(f64::from_bits(((1023_u64 - 6) << 52) | (r >> 12)));
        }
    }
}
