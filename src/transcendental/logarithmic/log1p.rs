// src/transcendental/logarithmic/log1p.rs

//! `log1p(x) = log(1 + x)`, correctly rounded, accurate near zero where a
//! naive `log(1 + x)` would lose every significant bit of x.
//!
//! # Method
//!
//! **Small branch, |x| < 2⁻⁸.** The series x − x²/2 + x³/3 + x⁴·(⋯),
//! summed by the shared `log1p_series_dd` (the same polynomial `log` uses
//! on its reduced argument), so x enters exactly and relative precision
//! holds at tiny x.
//!
//! **Otherwise.** u = 1 + x by `two_sum`, exact as uₕ + uₗ (for x in
//! (−1, −1/2] Sterbenz's lemma makes uₗ = 0). Then
//! log(1 + x) = log uₕ + log1p(uₗ/uₕ): the first term from the shared
//! `log_kernel_dd`, the second as c = fl(uₗ/uₕ). |c| ≤ 2⁻⁵³, so
//! log1p(c) − c is below c²/2 ≤ 2⁻¹⁰⁷, and c's rounding adds at most
//! 2⁻¹⁰⁶. Ziv's test with ε = 2⁻⁶³ decides.
//!
//! **Accurate path.** For |x| < 2⁻⁸ the degree-26 series directly in the
//! 192-bit number, whose exponent keeps full relative precision for tiny
//! results. Otherwise u = 1 + x in the 192-bit number, then the shared
//! `log_kernel_wide(u)`. That sum is exact for 2⁻⁸ ≤ |x| < 2¹³⁸ (x's last
//! bit is at or above 2⁻⁶¹, and 1 and x span at most 192 bits); above that
//! it is truncated by at most 2⁻¹⁹¹ of u, which moves log u by under 2⁻¹⁹⁰
//! against |log u| > 95. The result is within 2⁻¹⁶⁷ and is rounded once.
//!
//! # Correct rounding
//!
//! CORE-MATH's `log1p.wc` (commit `fd1314b1`) lists every input with at least
//! 43 identical bits after the rounding bit for −1 < x ≤ −`X_TINY_L` and
//! `X_TINY_L` ≤ x ≤ 0x1.6a5df33e01575p+101 (lines 142533–142537); the largest
//! run there is 99, which needs 2^−(54 + 99 + 1) = 2⁻¹⁵⁴, inside the 2⁻¹⁶⁷ the
//! accurate path reaches. The two gaps:
//!
//! - **|x| < `X_TINY_L` rounds to x** (`X_TINY_L` = 0x1.6a09e667f3bcdp−53,
//!   the domain's inner bound; the generator found the first double whose
//!   log1p does not round to itself to be exactly this one, for both signs).
//!   For |x| ≤ 2⁻⁵², log(1 + x) − x lies strictly between −x²/2 − |x|³ and
//!   −x²/2 + |x|³/3. **Positive x:** the value lies below x by less than
//!   x²/2. In x's binade [2⁻ᵏ⁻¹, 2⁻ᵏ) the spacing below x is 2⁻ᵏ⁻⁵³, or half
//!   that at x = 2⁻ᵏ⁻¹ exactly; so x is the nearest double when x²/2 is
//!   below a quarter of the binade's spacing, x² < 2⁻ᵏ⁻⁵⁴, which in the top
//!   binade [2⁻⁵³, 2⁻⁵²) reads x < √2·2⁻⁵³·… and holds below `X_TINY_L`
//!   (and with room in every lower binade, where x² shrinks four times as
//!   fast as the spacing). At the binade's bottom x = 2⁻⁵³ itself, where
//!   the nearer neighbor is half as far, x²/2 = 2⁻¹⁰⁷ equals a quarter of
//!   the spacing 2⁻¹⁰⁵, and the cubic term +x³/3 makes the gap strictly
//!   smaller, so it still rounds to x. **Negative x:** the value lies beyond
//!   x, away from zero, by less than x²/2 + |x|³, where the spacing is that
//!   of x's own binade, and the same comparison holds. No tie is possible:
//!   log(1 + x) is irrational at every nonzero double. The seam tests check
//!   the 32 doubles on each side of ±`X_TINY_L`.
//! - **x > 0x1.6a5df33e01575p+101.** There log(1 + x) = log x + δ with
//!   0 < δ < 1/x < 2⁻¹⁰¹·⁵, and `log1p` rounds as `log` wherever log x lies
//!   more than δ below a rounding breakpoint. log x is at least 70, so its
//!   ulp is at least 2⁻⁴⁶. Lefèvre and Muller's Property 2 (2003, p. 13)
//!   puts every log x more than 2⁻¹¹⁸ relative, so more than 2⁻¹¹², from
//!   every breakpoint, which exceeds 1/x for x ≥ 2¹¹²; there `log1p` and
//!   `log` round alike, and log1p's own distance from a breakpoint is over
//!   2⁻¹¹³. For 2¹⁰¹·⁵ < x < 2¹¹², CORE-MATH's `log.wc` (commit
//!   `cf6007c0`, lines 6371–6372) lists the worst cases of log with at
//!   least 47 identical bits after the rounding bit. The file words that statement as an expectation ("we
//!   should have all worst cases with 47 identical bits or more"). A
//!   complete search of 2¹⁰¹ ≤ x < 2¹¹² with `BaCSeL` 4.0 (commit
//!   `e372414b`, option `-m 48`), concluded 2026-11-21, reproduced the list
//!   exactly, which confirms it is complete there. So
//!   every unlisted x has log x more than 2⁻⁴⁸ ulp, so more than 2⁻⁹⁴, from
//!   every breakpoint, far above 1/x, and log1p's own distance is over
//!   2⁻⁹⁵. Each listed x in the gap is a finite case, checked directly
//!   against the oracle by a named test. The code needs no separate branch
//!   above the bound: the general path computes log(1 + x) itself, within
//!   2⁻¹⁶⁷.
//!
//! The bounds are sums of named terms in the "Error budgets" section below,
//! each checked at compile time. The small branch's polynomial terms are the
//! machine-checked claims `log1p_small` (`LOG1P_SMALL_POLY_BOUND`) and
//! `log1p_accurate` (`LOG1P_ACCURATE_POLY_BOUND`), proven by the checker's
//! series route, so (as for `log`) a claim C over |x| ≤ R gives
//! |E(x)| ≤ C·|x|/R.
//!
//! # Special values
//!
//! `log1p(NaN)` and `log1p(x)` for x < −1, −∞ included, are the canonical
//! NaN; `log1p(−1) = −∞`; `log1p(±0) = ±0` (sign kept); `log1p(+∞) = +∞`;
//! for |x| < `X_TINY_L`, exactly x.

use super::log::{
    LOG_ACCURATE_TOTAL, LOG_FAST_TOTAL, log_kernel_dd, log_kernel_wide, log1p_series_dd,
    log1p_series_wide,
};
use super::log_tables as t;
use crate::arith::dd::Dd;
use crate::arith::eft::two_sum;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};

// ===========================================================================
// Error budgets
// ===========================================================================

/// The fast path's stated relative bound, the ε the rounding test uses on
/// both branches.
const LOG1P_FAST_REL: f64 = neg_pow2(63);

/// Small branch: the polynomial's truncation relative to log1p(x): C·|x|/R
/// against |log1p(x)| ≥ |x|/(1 + |x|) ≥ |x|·(1 − 2⁻⁸): at most
/// (C/R)·(1 + 2⁻⁷), with R = 2⁻⁸.
const SMALL_POLY: f64 = t::LOG1P_SMALL_POLY_BOUND / t::LOG1P_SMALL * (1.0 + neg_pow2(7));

/// Small branch: the tail evaluated in doubles by Estrin's scheme, under
/// |x|⁴·2⁻⁵³·² absolute (as in `log`), so under |x|³·2⁻⁵³·¹ ≤ 2⁻⁷⁷·¹
/// relative to log1p(x).
const SMALL_TAIL: f64 = neg_pow2(76);

/// Small branch: the term x⁴·tail formed in doubles, off by at most 4.01u
/// of itself (as in `log`'s `LOG_FAST_Z4`), so under
/// 4.01u·|x|³·0.26·(1 + 2⁻⁷) ≤ 2⁻⁷⁶·⁹³ relative to log1p(x) for
/// |x| ≤ 2⁻⁸. The same holds for a double-double argument.
const SMALL_Z4: f64 = neg_pow2(76);

/// Small branch: the double-double operations, under 15u² relative (as for
/// `log`'s series, with |x| ≤ 2⁻⁸ in place of 2⁻⁷). Bounded by 2⁻¹⁰⁰.
const SMALL_DD: f64 = neg_pow2(100);

/// Small branch, total relative error.
const SMALL_TOTAL: f64 = SMALL_POLY + SMALL_TAIL + SMALL_Z4 + SMALL_DD;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const SMALL_BUDGET_HOLDS: () = assert!(SMALL_TOTAL * SUM_SLACK <= LOG1P_FAST_REL);

/// General branch: log1p(c) replaced by c = fl(uₗ/uₕ). |c| ≤ 2⁻⁵³, so the
/// replacement errs by under c²/2 ≤ 2⁻¹⁰⁷ and the division by under 2⁻¹⁰⁶;
/// against |log(1 + x)| ≥ 2⁻⁸·(1 − 2⁻⁹) for |x| ≥ 2⁻⁸, under 2⁻⁹⁷·³.
const GENERAL_C: f64 = neg_pow2(97);

/// General branch: the final double-double addition of c, under
/// 2u²·(1 + 2⁻⁴⁴) relative. Bounded by 2⁻¹⁰⁴.
const GENERAL_ADD: f64 = neg_pow2(104);

/// General branch, total relative error: the kernel's figure for log uₕ
/// (relative to log uₕ, which differs from log(1 + x) by under 2⁻⁵³ against
/// at least 2⁻⁸, so under 2⁻⁴⁴ relative: covered by `SUM_SLACK`'s headroom
/// many times over), plus c and the addition.
const GENERAL_TOTAL: f64 = LOG_FAST_TOTAL * (1.0 + neg_pow2(44)) + GENERAL_C + GENERAL_ADD;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const GENERAL_BUDGET_HOLDS: () = assert!(GENERAL_TOTAL * SUM_SLACK <= LOG1P_FAST_REL);

/// Accurate small branch: the degree-26 series' truncation relative to
/// log1p(x), (C/R)·(1 + 2⁻⁷), plus Horner's rule over 26 steps, under
/// 2⁻¹⁸⁶·² relative (as for `log`'s kernel). Bounded by 2⁻¹⁸⁵.
pub(in crate::transcendental) const ACC_SMALL_TOTAL: f64 =
    t::LOG1P_ACCURATE_POLY_BOUND / t::LOG1P_SMALL * (1.0 + neg_pow2(7)) + neg_pow2(185);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ACC_SMALL_BUDGET_HOLDS: () = assert!(ACC_SMALL_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// Accurate general branch: u = 1 + x truncated by at most 2⁻¹⁹¹ of u (only
/// above 2¹³⁸, where |log u| > 95): under 2⁻¹⁹⁶ relative; then the kernel's
/// figure, which already covers a 192-bit u's truncated product m·rⱼ.
const ACC_GENERAL_TOTAL: f64 = neg_pow2(196) + LOG_ACCURATE_TOTAL;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ACC_GENERAL_BUDGET_HOLDS: () = assert!(ACC_GENERAL_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The double-double-argument kernel's general branch: u = 1 + t formed by
/// the double-double addition errs by at most 4u²·(1 + t) (both terms
/// positive), 4u² of u, so it moves log u by under 4u²·(1 + 2⁻⁵¹) absolute,
/// against log1p(t) ≥ 2⁻⁸·(1 − 2⁻⁸) for tₕ ≥ 2⁻⁸: under 2⁻⁹⁷·⁹. Then u is a
/// normalized pair, |uₗ| ≤ ½ulp(uₕ), and the general branch's analysis
/// (c = uₗ/uₕ, |c| ≤ 2⁻⁵³) applies unchanged.
const DD_ARG_U: f64 = neg_pow2(97);

/// [`log1p_dd`]'s relative error, whichever branch serves: the small branch's
/// total (the same polynomial on a double-double argument; see its doc) or
/// the general branch's plus the formation of u. `asinh` and `atanh` build
/// on this figure.
pub(in crate::transcendental) const LOG1P_DD_TOTAL: f64 = if SMALL_TOTAL > GENERAL_TOTAL + DD_ARG_U
{
    SMALL_TOTAL
} else {
    GENERAL_TOTAL + DD_ARG_U
};

/// The 192-bit-argument kernel's general branch: u = 1 + t truncated by at
/// most 2⁻¹⁹¹ of u, moving log u by under 2⁻¹⁹¹·(1 + 2⁻⁵⁰) absolute, against
/// log1p(t) ≥ 2⁻⁸·⁰¹ (t rounds to at least 2⁻⁸ as a double, so
/// t ≥ 2⁻⁸·(1 − 2⁻⁵³)): under 2⁻¹⁸²·⁹ relative. The kernel's own figure
/// already covers the truncated product m·rⱼ of a 192-bit u.
const WIDE_ARG_U: f64 = neg_pow2(182);

/// [`log1p_wide_arg`]'s relative error before any rounding, whichever branch
/// serves. `asinh` and `atanh` build on this figure.
pub(in crate::transcendental) const LOG1P_WIDE_ARG_TOTAL: f64 =
    if ACC_SMALL_TOTAL > WIDE_ARG_U + LOG_ACCURATE_TOTAL {
        ACC_SMALL_TOTAL
    } else {
        WIDE_ARG_U + LOG_ACCURATE_TOTAL
    };

/// The target suffices for `log1p`: its largest run in the completeness
/// domain is 99, which needs 2^−(54 + 99 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const LOG1P_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 99 + 1));

// ===========================================================================
// The function
// ===========================================================================

/// `log(1 + x)`.
#[doc(alias = "ln_1p")]
#[doc(alias = "logp1")]
#[must_use]
pub const fn log1p(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if bits == 0xBFF0_0000_0000_0000 {
        return f64::NEG_INFINITY; // log1p(−1) = −∞
    }
    if bits > 0xBFF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // x < −1, −∞ included
    }
    if abs == 0x7FF0_0000_0000_0000 {
        return f64::INFINITY;
    }
    if abs < t::X_TINY_L.to_bits() {
        return x; // |x| < X_TINY_L: log1p(x) rounds to x (keeps ±0)
    }
    if let Some(r) = log1p_fast(x) {
        return r;
    }
    log1p_accurate(x)
}

/// The fast path.
#[inline]
const fn log1p_fast(x: f64) -> Option<f64> {
    if x > -t::LOG1P_SMALL && x < t::LOG1P_SMALL {
        return round_dd(log1p_series_dd(Dd::from_f64(x)), LOG1P_FAST_REL);
    }
    // 1 + x exactly as uh + ul; x > −1, so uh > 0.
    let (uh, ul) = two_sum(1.0, x);
    let c = ul / uh;
    round_dd(log_kernel_dd(uh).add_f64(c), LOG1P_FAST_REL)
}

/// The accurate path: the 192-bit value, rounded once.
#[inline]
const fn log1p_accurate(x: f64) -> f64 {
    log1p_wide(x).to_f64()
}

/// log(1 + x) in the 192-bit number, before the final rounding.
#[inline]
const fn log1p_wide(x: f64) -> Wide {
    if x > -t::LOG1P_SMALL && x < t::LOG1P_SMALL {
        return log1p_series_wide(Wide::from_f64(x));
    }
    log_kernel_wide(Wide::from_f64(1.0).add(Wide::from_f64(x)))
}

// ===========================================================================
// The kernels on a wider argument, shared with `asinh` and `atanh`
// ===========================================================================

/// log1p(t) for a positive, normalized double-double t (|tₗ| ≤ ½ulp(tₕ)),
/// within `LOG1P_DD_TOTAL` relative, before any rounding test. `log1p` itself
/// never calls it: its bits come from [`log1p_fast`] alone.
///
/// - **tₕ < 2⁻⁸:** the shared series on t itself. That is the polynomial
///   `log` already evaluates on a double-double argument z (its reduced
///   m·rⱼ − 1), so every term of the small branch's budget holds as stated:
///   the claim covers |t| ≤ 2⁻⁸ (tₕ ≤ 2⁻⁸ − 2⁻⁶¹ and |tₗ| ≤ 2⁻⁶²), the tail
///   is evaluated from tₕ alone with the dropped tₗ inside `SMALL_TAIL`'s
///   derivation (as in `log`'s), and the double-double operations are
///   `SMALL_DD`'s.
/// - **Otherwise:** u = 1 + t by the double-double addition (both positive,
///   so no cancellation), then log uₕ + uₗ/uₕ exactly as the general branch.
///   t is at most 2⁵⁴ (`atanh` next to 1), far inside the kernel's range.
#[inline]
pub(in crate::transcendental) const fn log1p_dd(t: Dd) -> Dd {
    if t.hi < t::LOG1P_SMALL {
        return log1p_series_dd(t);
    }
    let u = Dd::from_f64(1.0).add(t);
    log_kernel_dd(u.hi).add_f64(u.lo / u.hi)
}

/// log1p(t) for a positive 192-bit t, within `LOG1P_WIDE_ARG_TOTAL` relative,
/// before rounding. Below 2⁻⁸ (decided on t rounded to a double, which is
/// below 2⁻⁸ only when t is: rounding is monotone and 2⁻⁸ is a double) the
/// degree-26 series directly, keeping relative precision for tiny t;
/// otherwise the log kernel of 1 + t.
#[inline]
pub(in crate::transcendental) const fn log1p_wide_arg(t: Wide) -> Wide {
    if t.to_f64() < t::LOG1P_SMALL {
        return log1p_series_wide(t);
    }
    log_kernel_wide(Wide::from_f64(1.0).add(t))
}

#[cfg(test)]
mod tests {
    use super::{log1p_fast, log1p_wide};
    use crate::arith::wide::Wide;

    /// The accurate path keeps relative precision for tiny results, the
    /// property its direct series exists for. At |x| = 2⁻⁶⁶ the cubic term
    /// x³/3 is about 2⁻¹⁹⁹·⁶, below the 2⁻¹⁹¹ absolute truncation of any form
    /// that passes through log near 1, but some 66 bits deep in the series'
    /// 192-bit relative precision. So (v − x + x²/2)/x³ must come out at
    /// 1/3 − x/4 + …, to far better than the 2⁻²⁰ asked here.
    #[test]
    fn log1p_accurate_path_keeps_relative_precision_far_below_the_threshold() {
        for x in [
            f64::from_bits((1023_u64 - 66) << 52),
            -f64::from_bits((1023_u64 - 66) << 52),
            1.5 * f64::from_bits((1023_u64 - 70) << 52),
        ] {
            let v = log1p_wide(x);
            let xw = Wide::from_f64(x);
            let mut half_sq = xw.mul(xw);
            half_sq.exp -= 1;
            let d = v.sub(xw).add(half_sq).to_f64();
            let cube = x * x * x; // exact: x is a short significand times a power of two
            let ratio = d / cube;
            let want = 1.0 / 3.0 - x / 4.0;
            let err = (ratio - want).abs();
            assert!(
                err < f64::from_bits((1023_u64 - 20) << 52),
                "log1p_wide({x:e}): cubic coefficient {ratio:e}, want {want:e}"
            );
        }
    }

    /// The hardest published cases, evaluated **through the accurate path
    /// alone**: the 99-bit case inside the worst-case domain, a case on
    /// each branch, the doubles next to −1, the domain's upper end, and a
    /// listed `log` case in the upper gap.
    #[test]
    fn log1p_accurate_path_alone_decides_the_hard_cases() {
        for (x, want) in [
            (0x3CD8_0000_0000_0003_u64, 0x3CD7_FFFF_FFFF_FFFF_u64),
            (0xBFE0_0000_0000_0000, 0xBFE6_2E42_FEFA_39EF),
            (0x3FF0_0000_0000_0000, 0x3FE6_2E42_FEFA_39EF),
            (0xBFEF_FFFF_FFFF_FFFF, 0xC042_5E4F_7B27_37FA),
            (0x4646_A5DF_33E0_1575, 0x4051_96BD_FA24_0277),
            (0x4679_8B0C_8522_BF44, 0x4052_2386_8E37_B2AB),
            (0x7FEF_FFFF_FFFF_FFFF, 0x4086_2E42_FEFA_39EF),
        ] {
            let got = log1p_wide(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "accurate path at {x:#018X}");
        }
    }

    /// How often the fast path declines on a seeded sample: half uniform
    /// over (−1, 16), half log-uniform in magnitude below 2⁻⁸. The assert is
    /// a loose ceiling, as for `log`.
    #[test]
    fn log1p_fast_path_fraction_stays_small() {
        let mut state = 0x5EED_0000_0000_0003_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        let mut declined = 0_u32;
        let total = 65_536_u32;
        for i in 0..total {
            #[allow(
                clippy::cast_precision_loss,
                reason = "53 explicit bits survive the shift"
            )]
            let u = (next() >> 11) as f64 * f64::from_bits((1023_u64 - 53) << 52);
            let x = if i % 2 == 0 {
                -0.999 + 16.999 * u
            } else {
                let field = 970 + next() % 45; // 2^-53 .. 2^-9
                f64::from_bits(field << 52 | (next() & 0x000F_FFFF_FFFF_FFFF) | (next() & 1) << 63)
            };
            if log1p_fast(x).is_none() {
                declined += 1;
            }
        }
        assert!(
            declined * 16 < total,
            "the fast path declined {declined} of {total}"
        );
    }
}
