// src/transcendental/hyperbolic/acosh.rs

//! The inverse hyperbolic cosine `acosh(x) = log(x + √(x² − 1))`, correctly
//! rounded over the whole domain, computed as log1p(t) with
//! t = d + √(d·(d + 2)), d = x − 1, from the log kernels.
//!
//! # Method (Ziv's two steps)
//!
//! The definition (IEEE 754-2019 Table 9.1 (continued), p. 60) is rewritten
//! with d = x − 1 as acosh x = log1p(t), where
//!
//! ```text
//! t = (x + √(x² − 1)) − 1 = d + √(d·(d + 2)),
//! ```
//!
//! since x² − 1 = (x − 1)(x + 1) = d·(d + 2). Every term is nonnegative, so
//! t is formed with no subtraction after d itself, and d is exact: for
//! 1 ≤ x ≤ 2 by Sterbenz's lemma, and for 2 < x < 2⁵³ because x − 1 then
//! needs no more bits than x. log1p has condition number
//! t/((1 + t)·log1p t) ≤ 1 for t > 0, so t's relative error reaches the
//! result undamped at worst. Near x = 1, t ≈ √(2d) ≥ √(2⁻⁵¹), so the result is
//! never below 2⁻²⁵·⁶ and never subnormal, and the form keeps full relative
//! precision there, where x² − 1 would cancel.
//!
//! **Fast path, x < `A_BIG` = 2²⁸.** d + 2 by `two_sum` (exact, a
//! normalized pair); v = d·(d + 2) as a double-double; s = √v by the
//! double-double square root, after scaling v by 2⁵⁶ when it is below 1 so
//! that its head lies in the root's admitted range [1, 2⁵⁷] (the scaling and
//! its undoing by 2⁻²⁸ are exact); t = d + s; then the shared
//! double-double-argument log1p kernel. Ziv's test with ε = 2⁻⁶³.
//!
//! **Fast path, x ≥ `A_BIG`.** x² would overflow from 2⁵¹², so the large-
//! argument form is used instead:
//!
//! ```text
//! acosh x = log(2x) + log((1 + √(1 − y))/2) = log x + ln 2 − y/4 − R,  y = 1/x²,
//! ```
//!
//! where log((1 + √(1 − y))/2) = −y/4 − 3y²/32 − ⋯ has every term negative
//! for 0 < y < 1, so R > 0. With w = (1 − √(1 − y))/2, the function is
//! log(1 − w), w ≤ y/4 + y²/8, and −log(1 − w) ≤ w + w² for w ≤ 1/2, so
//! 0 < R < y²/4 ≤ 2⁻¹¹⁴ for x ≥ 2²⁸. The kept term y/4 is at most 2⁻⁵⁸,
//! about 2⁻⁶²·³ relative at `A_BIG`, at ε's scale, so it is kept; R is not.
//! log x comes from the shared `log_kernel_dd`, ln 2 is `log`'s split
//! constant, and x·x overflowing to +∞ (x ≥ 2⁵¹²) makes y/4 = 0, which errs
//! by under 2⁻¹⁰²⁴. This form never overflows, up to MAX.
//!
//! **Accurate path.** One formula over the whole domain, in the 192-bit
//! number, whose exponent never overflows: d = x − 1, v = d·(d + 2),
//! s = √v, t = d + s, then log1p(t) by the shared 192-bit-argument kernel
//! (its degree-26 series below t = 2⁻⁸, the log kernel of 1 + t above).
//! Within 2⁻¹⁶⁷, rounded once.
//!
//! # Correct rounding
//!
//! An accepted fast result is correctly rounded: the bound is rigorous and
//! the test exact. The accurate path is within 2⁻¹⁶⁷ relative. The Handbook
//! of Floating-Point Arithmetic (2010, Table 12.14, p. 455) gives the worst
//! cases of acosh over [1, 2⁹¹], at most 61 identical bits after the rounding
//! bit, and over [2⁹¹, 2¹⁰²⁴), at most 64; Lefèvre and Muller's Table 15
//! (2003, p. 22) agrees over [cosh(1/64), cosh(32)], with at most 61. So
//! every value is more than 2^−(54 + 64 + 1) relative from every breakpoint,
//! inside the target, and the single rounding is correct. The tables cover
//! the whole domain, so there are no gaps.
//!
//! **acosh(1) = +0 is the only exact case,** and no input is a midpoint:
//! for x > 1, x + √(x² − 1) is algebraic and not 1, so by the
//! Lindemann–Weierstrass theorem its logarithm is transcendental (Handbook
//! §12.4.1, pp. 429–430), never a double or a midpoint.
//!
//! The bounds are sums of named terms below, checked at compile time; the
//! only polynomial terms are the log kernels', inside their exported totals.
//!
//! # Special values
//!
//! `acosh(NaN)` and `acosh(x)` for x < 1, −∞ and ±0 included, are the
//! canonical NaN; `acosh(1) = +0`; `acosh(+∞) = +∞` (N3220 F.10.2.1,
//! p. 526).

use super::acosh_tables as t;
use crate::arith::dd::Dd;
use crate::arith::eft::two_sum;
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
const ACOSH_FAST_REL: f64 = neg_pow2(63);

/// The small branch's t, relative. d and d + 2 (an exact pair) carry no
/// error, and each later quantity is nonnegative, so a relative error in an
/// operand reaches a sum scaled by at most 1:
/// - v = (d + 2)·d (`mul_f64`): 3u².
/// - the scaling by 2⁵⁶ and back by 2⁻²⁸: exact (powers of two, every
///   quantity normal: v ≥ 2⁻⁵¹ and s ≥ 2⁻²⁵·⁵).
/// - s = √v: half of v's error, 1.5u², plus the root's 64u² (its
///   precondition holds: v's head is in [2⁵, 2⁵⁷] after scaling, since
///   v ≥ 2⁻⁵¹ when x ≥ 1 + 2⁻⁵², and v < (2²⁸)² below `A_BIG`): 65.5u².
/// - t = s + d (`add_f64`, both nonnegative): 65.5u² scaled by at most 1,
///   plus 2u²: 67.5u².
///
/// So t is within 67.5u² < 2⁻⁹⁹·⁹ relative, and log1p's condition number
/// ≤ 1 carries that to the result. Bounded by 2⁻⁹⁹.
const SMALL_T: f64 = neg_pow2(99);

/// The small branch's total relative error: t's error through log1p, and
/// the kernel's own (`log1p_dd`'s precondition holds: t is positive and
/// normalized, and at most 2²⁹).
const SMALL_TOTAL: f64 = SMALL_T + LOG1P_DD_TOTAL;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const SMALL_BUDGET_HOLDS: () = assert!(SMALL_TOTAL * SUM_SLACK <= ACOSH_FAST_REL);

/// The large branch's log x: the kernel's relative error, against log x,
/// which is below acosh x (log x ≥ 19.4 and acosh x > log x + 0.69), so at
/// most the same relative error against the result.
const BIG_LOG: f64 = LOG_FAST_TOTAL;

/// ln 2 as `log`'s split pair: within 2⁻⁹⁵ absolute, against acosh x > 20:
/// under 2⁻⁹⁹·³.
const BIG_LN2: f64 = neg_pow2(99);

/// The two additions: log x + ln 2 errs by at most 4u²·(log x + ln 2), and
/// adding −y/4 by at most 2u²·(log x + ln 2 + y/4), against a result within
/// 2⁻⁶⁰ of log x + ln 2: under 6.01u² < 2⁻¹⁰³·⁴.
const BIG_ADD: f64 = neg_pow2(103);

/// The dropped and rounded terms: R < 2⁻¹¹⁴; y/4 = 0.25/(x·x) rounds twice,
/// under 2.01u·2⁻⁵⁸ < 2⁻¹¹⁰; or is 0 once x·x overflows, under 2⁻¹⁰²⁴.
/// Against acosh x > 20, under 2⁻¹¹⁴. Bounded by 2⁻¹¹⁰.
const BIG_TAIL: f64 = neg_pow2(110);

/// The large branch's total relative error.
const BIG_TOTAL: f64 = BIG_LOG + BIG_LN2 + BIG_ADD + BIG_TAIL;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const BIG_BUDGET_HOLDS: () = assert!(BIG_TOTAL * SUM_SLACK <= ACOSH_FAST_REL);

/// The accurate path's t, relative, for a double x. d = x − 1 is exact for
/// x < 2¹⁹¹ (x and 1 span at most 192 bits) and truncated by at most 2⁻¹⁹¹
/// of d above; d + 2 likewise; each later operation truncates by at most
/// 2⁻¹⁹¹ of its result and the square root errs by at most 2⁻¹⁸⁸, and
/// errors pass through the nonnegative sums and products scaled by at most
/// 1: d 2⁻¹⁹¹; d + 2 2⁻¹⁹⁰; v ≤ 2⁻¹⁹¹ + 2⁻¹⁹⁰ + 2⁻¹⁹¹ = 2⁻¹⁸⁹; s ≤ 2⁻¹⁹⁰ +
/// 2⁻¹⁸⁸; t ≤ s's plus 2⁻¹⁹¹ + 2⁻¹⁹¹. In all under 2⁻¹⁸⁸ + 2⁻¹⁸⁹ < 2⁻¹⁸⁷·⁴.
/// Bounded by 2⁻¹⁸⁶.
const ACC_T: f64 = neg_pow2(186);

/// The accurate path's total relative error before the one rounding.
const ACC_TOTAL: f64 = ACC_T + LOG1P_WIDE_ARG_TOTAL;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ACC_BUDGET_HOLDS: () = assert!(ACC_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for `acosh`: its largest run is 64 (Handbook
/// Table 12.14), which needs 2^−(54 + 64 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ACOSH_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 64 + 1));

// ===========================================================================
// The function
// ===========================================================================

/// The inverse hyperbolic cosine.
#[must_use]
pub const fn acosh(x: f64) -> f64 {
    let bits = x.to_bits();
    if bits > 0x7FF0_0000_0000_0000 {
        // NaN of either sign, and every input with its sign bit set.
        return f64::from_bits(0x7FF8_0000_0000_0000);
    }
    if bits < 0x3FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // +0 ≤ x < 1
    }
    if bits == 0x3FF0_0000_0000_0000 {
        return 0.0; // acosh(1) = +0
    }
    if bits == 0x7FF0_0000_0000_0000 {
        return f64::INFINITY;
    }
    if let Some(r) = acosh_fast(x) {
        return r;
    }
    acosh_wide(Wide::from_f64(x)).to_f64()
}

/// 2⁵⁶ and 2⁻²⁸, the exact scaling that brings v's head into the
/// double-double root's range.
const TWO56: f64 = f64::from_bits((1023_u64 + 56) << 52);
const TWO_M28: f64 = f64::from_bits((1023_u64 - 28) << 52);

/// The fast path for 1 < x < +∞.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc's notation"
)]
const fn acosh_fast(x: f64) -> Option<f64> {
    if x >= t::A_BIG {
        let ln2 = Dd::from_sum(lt::LN2_HI, lt::LN2_LO); // exact pair
        let quarter_y = 0.25 / (x * x); // 0 once x·x overflows
        let big = log_kernel_dd(x).add(ln2).add_f64(-quarter_y);
        return round_dd(big, ACOSH_FAST_REL);
    }
    let d = x - 1.0; // exact: Sterbenz below 2, and x < 2^28 above
    let (dh, dl) = two_sum(d, 2.0);
    let v = Dd { hi: dh, lo: dl }.mul_f64(d);
    let s = if v.hi < 1.0 {
        v.scale(TWO56).square_root().scale(TWO_M28)
    } else {
        v.square_root()
    };
    let t = s.add_f64(d);
    round_dd(log1p_dd(t), ACOSH_FAST_REL)
}

/// acosh x for a 192-bit x ≥ 1, before the final rounding, within
/// `ACC_TOTAL` relative when x is a double above 1. The result is at least
/// 2⁻²⁶ and at most 710.5, always normal.
#[inline]
pub(in crate::transcendental) const fn acosh_wide(x: Wide) -> Wide {
    let d = x.sub(Wide::from_f64(1.0));
    let v = d.mul(d.add(Wide::from_f64(2.0)));
    let t = v.square_root().add(d);
    log1p_wide_arg(t)
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{ACC_TOTAL, acosh, acosh_fast, acosh_wide};
    use crate::arith::wide::Wide;
    use crate::transcendental::hyperbolic::acosh_tables as t;
    use crate::transcendental::hyperbolic::cosh::cosh_wide;

    /// 2^k as a double, for |k| ≤ 1022.
    fn pow2(k: i32) -> f64 {
        f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
    }

    /// The published worst cases and the data's deepest, evaluated
    /// **through the accurate path alone**.
    #[test]
    fn acosh_accurate_path_alone_decides_the_worst_cases() {
        for &(x, want) in &ACOSH_HARD {
            let got = acosh_wide(Wide::from_f64(f64::from_bits(x)))
                .to_f64()
                .to_bits();
            assert_eq!(got, want, "accurate acosh at {x:#018X}");
        }
    }

    /// The accurate path alone against values that come from no kernel of
    /// ours: mpmath at 400 bits, rounded to the 192-bit format. The path is
    /// within `ACC_TOTAL` (under 2⁻¹⁸⁰, asserted), the constant within 2⁻¹⁹¹
    /// and the difference truncates by 2⁻¹⁹¹ of itself, so the two agree to
    /// under 2⁻¹⁷⁹·⁹; the check asks for 2⁻¹⁷⁸. The arguments put t below and
    /// above the log1p switch and v far outside the double range.
    #[test]
    fn acosh_accurate_path_matches_the_reference_values() {
        assert!(
            ACC_TOTAL <= pow2(-180),
            "the accurate budget no longer fits the tolerance's derivation"
        );
        for (&x, want) in t::ACOSH_REF_ARGS.iter().zip(t::ACOSH_REF_VALUES.iter()) {
            let d = acosh_wide(Wide::from_f64(x)).sub(*want);
            assert!(
                d.is_zero() || d.exp <= want.exp - 179,
                "accurate acosh at {x:e}: difference 2^{} against 2^{}",
                d.exp,
                want.exp
            );
        }
    }

    /// cosh(acosh x) = x through both accurate kernels. y = acosh x is
    /// rounded to a double ŷ (within 2⁻⁵³ relative, the correctly rounded
    /// result), and cosh(ŷ) − x ≈ sinh(y)·(ŷ − y), so the relative gap is at
    /// most tanh(y)·y·2⁻⁵³ ≤ 710·2⁻⁵³ < 2⁻⁴³·⁴, plus both kernels' bounds
    /// (under 2⁻¹⁶⁷ each). The check asks for 2⁻⁴³·⁴·y/710 + 2⁻⁵⁰, which a
    /// lost term in either kernel would break.
    #[test]
    fn acosh_accurate_kernel_inverts_cosh() {
        for x in [
            1.0 + pow2(-40),
            1.0 + pow2(-12),
            1.375,
            2.0,
            7.5,
            1.0e6,
            pow2(40),
            pow2(300),
        ] {
            let y = acosh_wide(Wide::from_f64(x)).to_f64();
            let back = cosh_wide(y).to_f64();
            let rel = ((back - x) / x).abs();
            let tol = y * pow2(-53) * 1.01 + pow2(-50);
            assert!(rel <= tol, "cosh(acosh({x:e})) = {back:e}, rel {rel:e}");
        }
    }

    /// The fast path against the accurate path, across the seams at 1, 2
    /// and `A_BIG` (32 doubles each side where defined), on 8,192 inputs in
    /// [2²⁸, 2³⁰), and on a deterministic spread over (1, 2¹⁰²⁴), and its
    /// decline rate.
    #[test]
    fn acosh_fast_path_agrees_with_the_accurate_path() {
        fn check(x: f64, declined: &mut u32, total: &mut u32) {
            let want = acosh_wide(Wide::from_f64(x)).to_f64();
            *total += 1;
            match acosh_fast(x) {
                Some(r) => assert_eq!(r.to_bits(), want.to_bits(), "acosh at {x:e}"),
                None => *declined += 1,
            }
        }
        let (mut declined, mut total) = (0_u32, 0_u32);
        for k in 1..=64_u64 {
            check(
                f64::from_bits(0x3FF0_0000_0000_0000 + k),
                &mut declined,
                &mut total,
            );
        }
        for seam in [2.0_f64.to_bits(), t::A_BIG.to_bits()] {
            for k in 0..=64_u64 {
                check(f64::from_bits(seam - 32 + k), &mut declined, &mut total);
            }
        }
        let mut state = 0x00AC_05A0_0000_0001_u64;
        // Just above A_BIG, where the large branch's kept term y/4 is still
        // about 2⁻¹⁰ of an ulp of the result: dropping it misrounds about one
        // input in a thousand, so 8,192 inputs here see it.
        for _ in 0..8_192 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let x = f64::from_bits(((1023 + 28 + state % 2) << 52) | (state >> 12));
            check(x, &mut declined, &mut total);
        }
        for _ in 0..20_000 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            // Exponents 2^0 .. 2^1023, random significands, x > 1.
            let field = 1023 + state % 1024;
            let x = f64::from_bits((field << 52) | (state >> 12));
            if x > 1.0 {
                check(x, &mut declined, &mut total);
            }
        }
        assert!(declined * 16 < total, "declined {declined} of {total}");
    }

    /// Just above 1, where t ≈ √(2d) and the root's argument is scaled:
    /// the result is about √(2d) (its square about 2d), normal, and both
    /// paths agree.
    #[test]
    fn acosh_near_one_keeps_relative_precision() {
        for k in 1..=40_u64 {
            let x = f64::from_bits(0x3FF0_0000_0000_0000 + k * k);
            let r = acosh(x);
            let d = x - 1.0;
            // acosh(1 + d) = √(2d)·(1 − d/12 + ⋯), so r²/(2d) = 1 − d/6 + ⋯.
            assert!(
                r > 0.0 && (r * r / (2.0 * d) - 1.0).abs() < pow2(-20),
                "acosh({x:e}) = {r:e}"
            );
            assert_eq!(
                r.to_bits(),
                acosh_wide(Wide::from_f64(x)).to_f64().to_bits()
            );
        }
        assert_eq!(acosh(1.0).to_bits(), 0);
    }

    /// The fraction of each band's inputs that the fast path declines, so
    /// that reach the accurate path, on a seeded sample of 16,384 per band:
    /// each stays under a ceiling of 1/128 (the measured figures are in the
    /// installation record).
    #[test]
    fn acosh_accurate_path_fraction_per_band() {
        let mut state = 0x5EED_0000_0000_0F61_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        // (name, kind, lo, hi): kind 1 is 1 plus a log-uniform 2^lo..2^hi,
        // 2 log-uniform 2^lo..2^hi, 0 uniform on [lo, hi].
        let bands: [(&str, u8, f64, f64); 5] = [
            ("just above 1, 1 + 2^-52 to 1 + 2^-9", 1, -52.0, -9.0),
            ("(1, 2)", 0, 1.0, 2.0),
            ("(2, 2^28), log-uniform", 2, 1.0, 27.0),
            ("the A_BIG seam", 3, 0.0, 0.0),
            ("2^28 to 2^1023", 2, 28.0, 1023.0),
        ];
        let mut counts = [0_u32; 5];
        let n = 16_384_u32;
        for (i, &(_, kind, lo, hi)) in bands.iter().enumerate() {
            for _ in 0..n {
                let r = next();
                #[allow(clippy::cast_precision_loss, reason = "a 53-bit draw converts exactly")]
                let u = (r >> 11) as f64 / 9_007_199_254_740_992.0;
                #[allow(
                    clippy::cast_possible_truncation,
                    reason = "the exponent is within ±1023"
                )]
                let x = match kind {
                    1 => 1.0 + pow2((lo + (hi - lo) * u) as i32) * (1.0 + u),
                    2 => pow2((lo + (hi - lo) * u) as i32) * (1.0 + u),
                    3 => t::A_BIG * (0.999 + 0.002 * u),
                    _ => lo + (hi - lo) * u,
                };
                if x <= 1.0 || !x.is_finite() {
                    continue;
                }
                if acosh_fast(x).is_none() {
                    counts[i] += 1;
                }
            }
        }
        for (i, &(band, ..)) in bands.iter().enumerate() {
            assert!(
                counts[i] * 128 < n,
                "acosh: {band}: {} of {n}; all {counts:?}",
                counts[i]
            );
        }
    }

    /// The hard cases the accurate-path self-check runs: (input, acosh).
    static ACOSH_HARD: [(u64, u64); 11] = [
        (0x6A46_2A88_6136_29B6, 0x407D_6479_EBA7_C971), // run 64, Table 12.14 and the data's maximum
        (0x4F3C_9081_0D35_4618, 0x4065_4CD1_FEA7_663A), // run 63, Table 12.14
        (0x68E8_670D_E0B6_8CAD, 0x407C_7206_C1B7_53E4), // run 62
        (0x40C2_97DE_35D0_2E90, 0x4023_B562_D265_1A5D), // run 61, Tables 12.14 and 15
        (0x4549_1EC4_412C_344F, 0x404E_07E7_1BFC_F06F), // run 61, Table 12.14
        (0x3FF9_EFDC_A62B_700A, 0x3FF1_04B6_48F1_13A1), // run 55, Table 15
        (0x43DD_3DA5_59AA_99F5, 0x4046_22B8_47CE_156E), // run 58, the deepest in [2^28, 2^65)
        (0x3FFA_5BF3_ACFD_E4B2, 0x3FF1_5857_20F3_5CD9), // run 52, in (1, 2)
        (0x3FF0_0000_0000_0001, 0x3E56_A09E_667F_3BCC), // the double above 1
        (0x41B0_0000_0000_0001, 0x4034_19EC_B712_C481), // just above A_BIG: the large branch
        (0x7FEF_FFFF_FFFF_FFFF, 0x4086_33CE_8FB9_F87E), // MAX
    ];
}
