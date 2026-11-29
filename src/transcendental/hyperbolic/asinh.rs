// src/transcendental/hyperbolic/asinh.rs

//! The inverse hyperbolic sine `asinh(x) = log(x + √(x² + 1))`, correctly
//! rounded over the whole domain, computed as log1p(t) with
//! t = a + a²/(1 + √(1 + a²)) from the log kernels.
//!
//! # Method (Ziv's two steps)
//!
//! asinh is odd, so a = |x|. The definition (IEEE 754-2019 Table 9.1
//! (continued), p. 60) is rewritten as asinh a = log1p(t) with
//!
//! ```text
//! t = (a + √(a² + 1)) − 1 = a + a²/(1 + √(1 + a²)),
//! ```
//!
//! which forms t from positive terms only, with no subtraction. log1p has
//! condition number t/((1 + t)·log1p t) ≤ 1 for t > 0 (log1p t ≥ t/(1 + t)),
//! so t's relative error reaches the result undamped at worst, and nothing
//! in the function cancels.
//!
//! **Fast path, a < `A_MID` = 2⁻⁴.** a² exactly by `two_product`; v = 1 + a²;
//! s = √v by the double-double square root; t = a + a²/(1 + s) by the
//! double-double division and additions of positive terms; then the shared
//! double-double-argument log1p kernel. Ziv's test with ε = 2⁻⁶³. The
//! division form exists for this branch alone: it carries a²'s full
//! relative accuracy where s − 1 would cancel.
//!
//! **Fast path, `A_MID` ≤ a < `A_BIG` = 2²⁶.** Here 1 + t = a + s directly
//! (both positive, no cancellation, no division): asinh a = log(a + s), by
//! the shared log kernel on the head with the low part folded in as
//! `log1p_dd`'s general branch folds its own. The threshold keeps the
//! result at least asinh(2⁻⁴) > 2⁻⁴·(1 − 2⁻¹¹), so an error of a + s
//! reaches the result amplified by at most 1/log(a + s) < 17 (`MID_AMP`).
//!
//! **Fast path, a ≥ `A_BIG`.** a² would overflow from 2⁵¹², so the large-
//! argument form is used instead:
//!
//! ```text
//! asinh a = log(2a) + log((1 + √(1 + y))/2) = log a + ln 2 + y/4 − R,  y = 1/a²,
//! ```
//!
//! where log((1 + √(1 + y))/2) = y/4 − 3y²/32 + ⋯ is alternating with
//! decreasing terms for y < 1, so 0 < R < 3y²/32 = 3/(32a⁴) ≤ 3·2⁻¹⁰⁹. The
//! kept term y/4 is at most 2⁻⁵⁴ absolute, about 2⁻⁵⁸·² relative at `A_BIG`,
//! far above ε, so it cannot be dropped; R can. log a comes from the shared
//! `log_kernel_dd`, ln 2 is `log`'s split constant, and a·a overflowing to
//! +∞ (a ≥ 2⁵¹²) makes y/4 = 0, which errs by under 2⁻¹⁰²⁴. This form never
//! overflows, up to MAX.
//!
//! **Accurate path.** One formula over the whole domain, in the 192-bit
//! number, whose exponent never overflows: a², v = 1 + a², s = √v,
//! t = a + a²/(1 + s), then log1p(t) by the shared 192-bit-argument kernel
//! (its degree-26 series below t = 2⁻⁸, the log kernel of 1 + t above).
//! Within 2⁻¹⁶⁷, rounded once.
//!
//! # Correct rounding
//!
//! An accepted fast result is correctly rounded: the bound is rigorous and the
//! test exact. The accurate path is within 2⁻¹⁶⁷ relative. CORE-MATH's
//! `asinh.wc` (commit `fd1314b1`, lines 21–22) lists every input with at least
//! 43 identical bits after the rounding bit on [0x1.7137449123ef6p−26, 2¹⁰²⁴),
//! from a finished `BaCSeL` search (`-m 44`); the largest run there is 72, at
//! 0x1.e000000000fd2p−20, which needs 2^−(54 + 72 + 1), inside the target.
//! Lefèvre and Muller's Table 17 (2003, p. 23) is an independent second source
//! on [sinh(2⁻²⁵), 2¹⁰²⁴) and agrees: its largest printed run is 72, at the
//! same input. The domain runs to the end of the function's domain, so the
//! only gap is the tiny one:
//!
//! - **|x| < `X_TINY_AS` rounds to x.** For 0 < x < 1 the alternating
//!   series puts x − asinh x strictly between x³/6 − 3x⁵/40 and x³/6, so the
//!   result lies **below** x and the gap that binds is the one to the next
//!   double down. Off a binade's lower edge that gap is ulp(x); in the binade
//!   [2⁻²⁶, 2⁻²⁵) the demand x − asinh x < 2⁻⁷⁹ holds up to near
//!   ∛6·2^(−79/3), with room to spare in every lower binade (x³ shrinks
//!   eight times as fast as the ulp). At x = 2⁻ᵏ the next double down is
//!   only ulp/4 away, so the demand sharpens to x³/6 < 2⁻ᵏ⁻⁵⁴, which holds
//!   for every k ≥ 26 (at k = 26: 2⁻⁷⁸/6 < 2⁻⁸⁰); the powers of two from
//!   2⁻²⁶ down to the smallest subnormal are each checked by the oracle.
//!   Subnormal x: x³/6 is far below half an ulp. No tie is possible: asinh x
//!   is irrational at every nonzero double. `X_TINY_AS` is the generator's
//!   first double that does not round to itself, one double above
//!   `asinh.wc`'s range start, whose first input still rounds to x (the
//!   range start is where the search began); the seam tests check the 32
//!   doubles on each side. Negative x follows by oddness.
//!
//! The bounds are sums of named terms below, checked at compile time; the
//! only polynomial terms are the log kernels', inside their exported totals.
//!
//! # Special values
//!
//! `asinh(NaN)` is the canonical NaN; `asinh(±0) = ±0`; `asinh(±∞) = ±∞`;
//! for |x| < `X_TINY_AS`, exactly x.

use super::asinh_atanh_tables as t;
use crate::arith::dd::Dd;
use crate::arith::eft::two_product;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};
use crate::transcendental::logarithmic::log::{LOG_FAST_TOTAL, log_kernel_dd};
use crate::transcendental::logarithmic::log_tables as lt;
use crate::transcendental::logarithmic::log1p::{
    LOG1P_DD_TOTAL, LOG1P_WIDE_ARG_TOTAL, log1p_dd, log1p_wide_arg,
};

// ===========================================================================
// Error budgets
// ===========================================================================

/// The fast path's stated relative bound, the ε the rounding test uses on
/// both branches.
const ASINH_FAST_REL: f64 = neg_pow2(63);

/// The small branch's t, relative. a² is exact. Each later quantity is
/// positive, so a relative error in an operand reaches a sum or quotient
/// scaled by at most 1:
/// - v = 1 + a² (`add_f64`, both positive): 2u².
/// - s = √v: half of v's error, u², plus the square root's 64u²: 65u².
/// - 1 + s (`add_f64`): s's 65u² scaled by s/(1 + s) ≤ 1, plus 2u²: 67u².
/// - a²/(1 + s) (`Dd::div`, 16u²; its precondition holds: a² is in
///   [2⁻⁵², 2⁻⁷], 1 + s in [2, 2.01], every intermediate between 2⁻¹⁰⁶ and
///   2⁵⁴): 67u² + 16u² = 83u².
/// - t = a + a²/(1 + s) (`add_f64`): the quotient's 83u² scaled by at most 1,
///   plus 2u²: 85u².
///
/// So t is within 85u² < 2⁻⁹⁹·⁵ relative (u = 2⁻⁵³), and log1p's condition
/// number ≤ 1 carries that to the result. Bounded by 2⁻⁹⁹.
const SMALL_T: f64 = neg_pow2(99);

/// The small branch's total relative error: t's error through log1p, and
/// the kernel's own.
const SMALL_TOTAL: f64 = SMALL_T + LOG1P_DD_TOTAL;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const SMALL_BUDGET_HOLDS: () = assert!(SMALL_TOTAL * SUM_SLACK <= ASINH_FAST_REL);

/// The middle branch's u = a + s, relative: s's 65u² (as the small
/// branch's) scaled by s/(a + s) ≤ 1, plus the addition's 2u²: 67u².
/// Bounded by 2⁻⁹⁶.
const MID_U: f64 = neg_pow2(96);

/// The middle branch's amplification: an error of u = a + s reaches
/// log(a + s) divided by log(a + s) = asinh a ≥ asinh(`A_MID`) >
/// 2⁻⁴·(1 − 2⁻¹¹) (the series a − a³/6 + ⋯ is alternating with decreasing
/// terms), so scaled by at most 16·(1 + 2⁻¹⁰) < 17.
const MID_AMP: f64 = 17.0;

/// The middle branch's kernel: `log_kernel_dd`'s exported total, relative
/// to log(uₕ), which is the result up to the low-part correction.
const MID_KERNEL: f64 = LOG_FAST_TOTAL;

/// The middle branch's low-part fold: log u = log uₕ + log(1 + uₗ/uₕ),
/// with |uₗ/uₕ| ≤ u. The identity's curvature (u²/2), the division's
/// rounding (u·u), and the final `add_f64` (2u² of the sum) are absolute
/// at the u² scale against a result above 2⁻⁵: under 2⁻⁹⁵.
const MID_CORR: f64 = neg_pow2(95);

/// The middle branch's total relative error.
const MID_TOTAL: f64 = MID_U * MID_AMP + MID_KERNEL + MID_CORR;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const MID_BUDGET_HOLDS: () = assert!(MID_TOTAL * SUM_SLACK <= ASINH_FAST_REL);

/// The large branch's log a: the kernel's relative error, against log a,
/// which is below asinh a (log a ≥ 18.02 and asinh a > log a + 0.69), so at
/// most the same relative error against the result.
const BIG_LOG: f64 = LOG_FAST_TOTAL;

/// ln 2 as `log`'s split pair: within 2⁻⁵³·|`LN2_LO`| < 2⁻⁹⁵ of ln 2, against
/// asinh a > 18.7: under 2⁻⁹⁹·².
const BIG_LN2: f64 = neg_pow2(99);

/// The two additions: log a + ln 2 errs by at most 4u²·(log a + ln 2) and
/// adding y/4 by at most 2u² of the sum (all positive): 6u² < 2⁻¹⁰³·⁴.
const BIG_ADD: f64 = neg_pow2(103);

/// The dropped and rounded terms: R < 3·2⁻¹⁰⁹; y/4 = 0.25/(a·a) rounds twice,
/// under 2.01u·2⁻⁵⁴ < 2⁻¹⁰⁶; or is 0 once a·a overflows, under 2⁻¹⁰²⁴. Against
/// asinh a > 18.7, under 2⁻¹¹⁰.
const BIG_TAIL: f64 = neg_pow2(110);

/// The large branch's total relative error.
const BIG_TOTAL: f64 = BIG_LOG + BIG_LN2 + BIG_ADD + BIG_TAIL;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const BIG_BUDGET_HOLDS: () = assert!(BIG_TOTAL * SUM_SLACK <= ASINH_FAST_REL);

/// The accurate path's t, relative, for a double a (exact in the 192-bit
/// number). Each operation truncates by at most 2⁻¹⁹¹ of its result, the
/// square root errs by at most 2⁻¹⁸⁸, and the division by at most 2⁻¹⁸⁷;
/// errors pass through the positive sums and quotient scaled by at most 1:
/// a² 2⁻¹⁹¹; v ≤ 2⁻¹⁹⁰; s ≤ 2⁻¹⁹¹ + 2⁻¹⁸⁸; 1 + s ≤ 2⁻¹⁹⁰ + 2⁻¹⁸⁸; the
/// quotient adds a²'s 2⁻¹⁹¹ and the division's 2⁻¹⁸⁷; t adds 2⁻¹⁹¹. In all
/// under 2⁻¹⁸⁷ + 2⁻¹⁸⁸ + 4·2⁻¹⁹¹ < 2⁻¹⁸⁶·³. Bounded by 2⁻¹⁸⁶.
const ACC_T: f64 = neg_pow2(186);

/// The accurate path's total relative error before the one rounding.
const ACC_TOTAL: f64 = ACC_T + LOG1P_WIDE_ARG_TOTAL;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ACC_BUDGET_HOLDS: () = assert!(ACC_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for `asinh`: its largest run on the completeness
/// domain is 72, which needs 2^−(54 + 72 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ASINH_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 72 + 1));

// ===========================================================================
// The function
// ===========================================================================

/// The inverse hyperbolic sine.
#[must_use]
pub const fn asinh(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if abs < t::X_TINY_AS.to_bits() || abs == 0x7FF0_0000_0000_0000 {
        return x; // |x| < X_TINY_AS rounds to x (±0, subnormals); asinh(±∞) = ±∞
    }
    let a = f64::from_bits(abs);
    let r = if let Some(r) = asinh_fast(a) {
        r
    } else {
        asinh_wide(Wide::from_f64(a)).to_f64()
    };
    if bits >> 63 == 1 { -r } else { r } // odd: negation is exact
}

/// The middle branch's lower edge, 2⁻⁴: above it 1/asinh(a) < 17
/// (`MID_AMP`), below it the division form guards the cancellation in
/// s − 1.
const A_MID: f64 = 0.0625;

/// The fast path for a = |x| in [`X_TINY_AS`, MAX].
#[inline]
const fn asinh_fast(a: f64) -> Option<f64> {
    if a >= t::A_BIG {
        let ln2 = Dd::from_sum(lt::LN2_HI, lt::LN2_LO); // exact pair
        let quarter_y = 0.25 / (a * a); // 0 once a·a overflows
        let big = log_kernel_dd(a).add(ln2).add_f64(quarter_y);
        return round_dd(big, ASINH_FAST_REL);
    }
    let (sq, sq_err) = two_product(a, a); // a² exactly, a normalized pair
    let a2 = Dd { hi: sq, lo: sq_err };
    let s = a2.add_f64(1.0).square_root();
    if a >= A_MID {
        // 1 + t = a + s exactly in exact arithmetic: a² = (s − 1)(s + 1).
        // Both terms are positive, so no cancellation and no division.
        let u = s.add_f64(a);
        let mid = log_kernel_dd(u.hi).add_f64(u.lo / u.hi);
        return round_dd(mid, ASINH_FAST_REL);
    }
    let t = a2.div(s.add_f64(1.0)).add_f64(a);
    round_dd(log1p_dd(t), ASINH_FAST_REL)
}

/// asinh a for a positive 192-bit a, before the final rounding, within
/// `ACC_TOTAL` relative when a is a double (exact). The result is at least
/// 2⁻²⁷ and at most 710.5, always normal.
#[inline]
pub(in crate::transcendental) const fn asinh_wide(a: Wide) -> Wide {
    let one = Wide::from_f64(1.0);
    let a2 = a.mul(a);
    let s = a2.add(one).square_root();
    let t = a2.div(s.add(one)).add(a);
    log1p_wide_arg(t)
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{A_MID, asinh_fast, asinh_wide};
    use crate::arith::wide::Wide;
    use crate::transcendental::hyperbolic::asinh_atanh_tables as t;

    /// 2^k as a double, for |k| ≤ 1022.
    fn pow2(k: i32) -> f64 {
        f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
    }

    /// The deepest cases of the CORE-MATH data, Lefèvre and Muller's
    /// Table 17, the threshold double, an input past `A_BIG`, and MAX,
    /// evaluated **through the accurate path alone**.
    #[test]
    fn asinh_accurate_path_alone_decides_the_worst_cases() {
        for &(x, want) in &ASINH_HARD {
            let got = asinh_wide(Wide::from_f64(f64::from_bits(x)))
                .to_f64()
                .to_bits();
            assert_eq!(got, want, "accurate asinh at {x:#018X}");
        }
    }

    /// The accurate kernel against asinh(2a·√(1 + a²)) = 2·asinh a, the
    /// left side evaluated on a 192-bit argument b = 2a·s with s the kernel's
    /// own square root. b carries s's error (2⁻¹⁸⁸) and two truncations, under
    /// 2⁻¹⁸⁷·⁵ relative, which reaches asinh b scaled by its condition number
    /// (at most 1); each side's kernel is within about 2⁻¹⁸⁰; so the sides
    /// agree to 2⁻¹⁷⁸ unless a step is wrong. The two sides run t through
    /// different branches and magnitudes (a from 2⁻⁹ to 2²⁰⁰), so a shortened
    /// Newton iteration or a lost term does not cancel between them.
    #[test]
    fn asinh_accurate_kernel_meets_the_doubling_identity() {
        let one = Wide::from_f64(1.0);
        for a in [3.0 * pow2(-9), 0.013, 0.3, 1.375, 7.5, 1.0e6, pow2(200)] {
            let aw = Wide::from_f64(a);
            let s = aw.mul(aw).add(one).square_root();
            let mut b = aw.mul(s);
            b.exp += 1; // 2a·s: doubling is exact
            let lhs = asinh_wide(b);
            let mut rhs = asinh_wide(aw);
            rhs.exp += 1;
            let d = lhs.sub(rhs).to_f64().abs();
            let v = lhs.to_f64().abs();
            assert!(
                d <= v * pow2(-178),
                "asinh(2a√(1+a²)) − 2·asinh a = {d:e} at a = {a:e}"
            );
        }
    }

    /// The accurate path alone against values that come from no kernel of
    /// ours: `asinh` at the generator's three reference arguments, computed by
    /// mpmath at 400 bits and rounded to the 192-bit format (within 2⁻¹⁹¹
    /// relative, which the oracle suite proves). The arguments 2⁻¹⁰, 1, and 2⁶⁰⁰ put t below and above the log1p switch and a² far outside the double range. The path lies
    /// within `ACC_TOTAL` of the true value, under 2⁻¹⁸⁰ (asserted below),
    /// the constant within 2⁻¹⁹¹, and the subtraction forming the difference
    /// truncates by 2⁻¹⁹¹ of it, so the two agree to under 2⁻¹⁷⁹·⁹; the check
    /// asks for 2⁻¹⁷⁸. It sees what the doubling identity cannot: an error
    /// that scales every accurate result by the same factor 1 + δ leaves
    /// f(y) = 2·f(a) intact, but moves each value here by δ.
    #[test]
    fn asinh_accurate_path_matches_the_reference_values() {
        assert!(
            super::ACC_TOTAL <= pow2(-180),
            "the accurate budget no longer fits the tolerance's derivation"
        );
        for (&a, want) in t::ASINH_REF_ARGS.iter().zip(t::ASINH_REF_VALUES.iter()) {
            let got = asinh_wide(Wide::from_f64(a));
            let d = got.sub(*want);
            // |d| < 2^(d.exp + 1) and |want| ≥ 2^want.exp, so d.exp ≤
            // want.exp − 179 gives |d| < 2⁻¹⁷⁸·|want|.
            assert!(
                d.is_zero() || d.exp <= want.exp - 179,
                "accurate asinh at {a:e}: difference 2^{} against 2^{}",
                d.exp,
                want.exp
            );
        }
    }

    /// How often the fast path declines on a seeded sample: half log-uniform
    /// over [2⁻²⁶, 2³⁰], half uniform on (0, 8). A measured constant of this
    /// build; the assert is a loose ceiling.
    #[test]
    fn asinh_fast_path_fraction_stays_small() {
        let mut state = 0x5EED_0000_0000_0006_u64;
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
                f64::from_bits((997 + next() % 57) << 52 | (next() & 0x000F_FFFF_FFFF_FFFF))
            } else {
                #[allow(
                    clippy::cast_precision_loss,
                    reason = "53 explicit bits survive the shift"
                )]
                let u = (next() >> 11) as f64 * pow2(-53);
                8.0 * u
            };
            if a < t::X_TINY_AS {
                continue;
            }
            total += 1;
            if asinh_fast(a).is_none() {
                declined += 1;
            }
        }
        assert!(
            declined * 16 < total,
            "the fast path declined {declined} of {total}"
        );
    }

    /// The hard cases the accurate-path self-check runs: (input, asinh).
    static ASINH_HARD: [(u64, u64); 12] = [
        (0x3EBE_0000_0000_0FD2, 0x3EBD_FFFF_FFFF_FE3E), // run 72, the data's maximum (also Table 17's first)
        (0x3ECE_0000_0000_3F48, 0x3ECD_FFFF_FFFF_F8F8), // run 66
        (0x3F88_7239_BBD7_8F6E, 0x3F88_7213_B0D6_0CCF), // Table 17
        (0x400F_D263_4CA3_C97C, 0x4000_B6E1_30C4_28A0), // Table 17
        (0x4265_C452_E0E3_7569, 0x403C_089F_CF16_6171), // Table 17
        (0x6A46_2A88_6136_29B6, 0x407D_6479_EBA7_C971), // Table 17, run 64
        (0x4F3C_9081_0D35_4618, 0x4065_4CD1_FEA7_663A), // a deep case past 2^244
        (0x68E8_670D_E0B6_8CAD, 0x407C_7206_C1B7_53E4), // a deep case past 2^655
        (0x4549_1EC4_412C_344F, 0x404E_07E7_1BFC_F06F), // a deep case past 2^85
        (0x3E57_1374_4912_3EF7, 0x3E57_1374_4912_3EF6), // X_TINY_AS, the first input off the shortcut
        (0x4190_0000_0000_0001, 0x4032_B708_8723_20E2), // just above A_BIG: the large branch
        (0x7FEF_FFFF_FFFF_FFFF, 0x4086_33CE_8FB9_F87E), // MAX
    ];

    /// The middle branch against the accurate path: across the seam at
    /// `A_MID` (32 doubles each side), and on a deterministic spread over
    /// [2⁻⁴, 2²⁶), every accepted fast result equals the accurate path's
    /// rounding, and the fast path declines rarely.
    #[test]
    fn asinh_mid_branch_agrees_with_the_accurate_path() {
        fn check(a: f64, declined: &mut u32, total: &mut u32) {
            let want = asinh_wide(Wide::from_f64(a)).to_f64();
            *total += 1;
            match asinh_fast(a) {
                Some(r) => assert_eq!(r.to_bits(), want.to_bits(), "asinh at {a:e}"),
                None => *declined += 1,
            }
        }
        let (mut declined, mut total) = (0_u32, 0_u32);
        let mid = A_MID.to_bits();
        for k in 0..=64_u64 {
            check(f64::from_bits(mid - 32 + k), &mut declined, &mut total);
        }
        let mut state = 0x00A5_1239_0000_0001_u64;
        for _ in 0..20_000 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            // Exponents 2^-5..2^26, random significands.
            let field = 1018 + state % 31;
            check(
                f64::from_bits((field << 52) | (state >> 12)),
                &mut declined,
                &mut total,
            );
        }
        assert!(declined * 16 < total, "declined {declined} of {total}");
    }
}
