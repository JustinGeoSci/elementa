// src/transcendental/logarithmic/log10p1.rs

//! `log10p1(x) = log₁₀(1 + x)`, correctly rounded over the whole domain,
//! accurate near zero where a naive `log10(1 + x)` would lose every
//! significant bit of x.
//!
//! # Method (Ziv's two steps, on `log1p`'s kernels)
//!
//! log₁₀(1 + x) = log₁₀e·log1p(x) (`log10p1` is IEEE 754-2019 Table 9.1,
//! p. 59). The fast path forms log1p(x) as a double-double exactly as
//! `log1p`'s own fast path does, through the same shared kernels, and
//! multiplies it by log₁₀e as the double-double pair `LOG10E_HI` +
//! `LOG10E_LO`:
//!
//! - **|x| < 2⁻⁸:** the shared series x − x²/2 + x³/3 + x⁴·(⋯) on x itself
//!   (`log1p_series_dd`), so x enters exactly and relative precision holds
//!   for tiny x.
//! - **Otherwise:** u = 1 + x by `two_sum`, exact as uₕ + uₗ, then
//!   log uₕ + c with c = uₗ/uₕ, from the shared `log_kernel_dd`.
//!
//! A product by a constant adds relative errors, so nothing here cancels.
//! Ziv's test with ε = 2⁻⁶³ decides.
//!
//! The accurate path sums the degree-26 series in the 192-bit number for
//! |x| < 2⁻⁸ and multiplies by log₁₀e at 192 bits; otherwise it forms
//! u = 1 + x at 192 bits (exact for |x| < 2¹³⁸, truncated by at most 2⁻¹⁹¹
//! of u above) and evaluates log₁₀ u = e·log₁₀2 + log₁₀e·s with `log10`'s
//! own 192-bit kernel, log₁₀2 at two words. It rounds once, at subnormal
//! precision where the result is subnormal.
//!
//! # Correct rounding
//!
//! An accepted fast-path result is correctly rounded: its bound is
//! rigorous and the test exact. The accurate path is within 2⁻¹⁶⁷ relative
//! of log₁₀(1 + x). On each range below every value is farther than that
//! from every breakpoint at the result's own precision, since the stated
//! *m* (identical bits after the rounding bit) is at most 68, so the
//! margin is at least 2^−(54 + 68 + 1), and the single rounding is correct.
//!
//! - **[−0x1.fffffffffffffp−1, −0x1.ffffffffffffep−111) ∪ [2⁻¹¹⁰, 2¹⁰²⁴),
//!   other than the exact inputs below:** CORE-MATH's `log10p1.wc` (commit
//!   `48b66d27`), lines 43–48, its first and third sets: every input with at
//!   least 43 identical bits after the rounding bit is listed, from a
//!   finished `BaCSeL` search (`-m 44`); the deepest has 68.
//! - **0x1.8p−1073 ≤ |x| < 0x1.26bb1bbb55517p−1021, subnormal results
//!   included:** the same lines, its second set, which the file states was
//!   searched for both signs; the deepest has 56.
//! - **|x| = 2⁻¹⁰⁷⁴ and 2⁻¹⁰⁷³:** log₁₀(1 + x) is within 2⁻²¹⁴⁰ of x·log₁₀e,
//!   which is 0.434 and 0.869 of the least subnormal, far from the midpoint
//!   0.5 and from 1, so the results are ±0 and ±2⁻¹⁰⁷⁴.
//! - **0x1.26bb1bbb55517p−1021 ≤ |x| < 2⁻¹¹⁰, both signs:** a complete search
//!   of that range, both signs, concluded 2026-12-06, using Lefèvre's linear
//!   algorithm (Handbook of Floating-Point Arithmetic, 2010, §12.4.5,
//!   Algorithm 12.1, pp. 436–442), listed every input with at least 43
//!   identical bits after the rounding bit; the deepest has 50. Together
//!   with the second set it covers every negative x above −2⁻¹¹⁰, so the
//!   function needs no symmetry argument.
//!
//! What the data leaves out is closed here:
//!
//! - **Exact cases, 1 + x = 10ᵏ, k in [1, 15].** log₁₀(1 + x) is rational
//!   only when 1 + x is an integer power of ten (unique factorization), and
//!   then it is the integer k. A double x with 1 + x = 10ᵏ needs k ≥ 1 (a
//!   negative power of ten is not dyadic) and 10ᵏ − 1 below 2⁵³, so k ≤ 15.
//!   The test is exact: `two_sum` gives 1 + x as uₕ + uₗ, and the case holds
//!   exactly when uₗ = 0 and uₕ is 10ᵏ, read from `exp10`'s exact table by
//!   its exponent. Every other input gives an irrational value, never a
//!   double or a midpoint.
//!
//! # The tiny band takes the accurate path
//!
//! Below `X_SCALE` = 2⁻⁹⁶⁰ every input goes to the accurate path, as for
//! `log2p1`: there a product formed in the fast path could fall under
//! `two_product`'s exactness floor 2⁻⁹⁶⁹. Every subnormal result lies
//! inside this band (it needs |x| < 2⁻¹⁰²²·ln 10), so the fast path only ever
//! rounds normal results. From the band's edge up, every intermediate is
//! either normal or an absolute rounding of at most 2⁻¹⁰⁷⁵ against a result
//! of at least 2⁻⁹⁶¹·³ (`UNDERFLOW`), and the test's error term rel·|hi|
//! rounds at most twice by 2⁻¹⁰⁷⁵, under 2⁻⁴⁹·⁷ of itself, which its 2⁻⁴⁰
//! inflation absorbs.
//!
//! # Special values
//!
//! `log10p1(NaN)` and `log10p1(x)` for x < −1, −∞ included, are the
//! canonical NaN; `log10p1(−1) = −∞`; `log10p1(±0) = ±0` (sign kept);
//! `log10p1(+∞) = +∞` (N3220 F.10.3.13, p. 528).

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_possible_wrap,
    reason = "the casts read an exponent field, in 0..2048, as an index into a \
              74-entry table, and that table's k, in 1..=22, as a double"
)]

use super::log::{log_kernel_dd, log1p_series_dd, log1p_series_wide};
use super::log_tables as tl;
use super::log1p::{ACC_SMALL_TOTAL, LOG1P_DD_TOTAL};
use super::log2p1_log10p1_tables as t;
use super::log10::{L10_ACCURATE_TOTAL, log10_kernel_wide};
use super::log10_tables as t10;
use crate::arith::dd::Dd;
use crate::arith::eft::two_sum;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};
use crate::transcendental::exponential::exp10_tables as te;

// ===========================================================================
// Error budgets
// ===========================================================================
//
// As for log2p1: each budget is a sum of named terms, the polynomial terms
// inside log1p's and log10's exported totals, checked at compile time.

/// The fast path's stated relative bound, the ε the rounding test uses on
/// both branches.
const LOG10P1_FAST_REL: f64 = neg_pow2(63);

/// log1p(x) as a double-double, relative to log1p(x), by `log1p`'s own two
/// branches: `LOG1P_DD_TOTAL` bounds both (see log2p1.rs).
const P1_KERNEL: f64 = LOG1P_DD_TOTAL;

/// The constant: `LOG10E_HI` + `LOG10E_LO` is within 2⁻¹⁰⁶ relative of
/// log₁₀e. Bounded by 2⁻¹⁰⁵.
const P1_CONSTANT: f64 = neg_pow2(105);

/// The double-double product, at most 7u² < 2⁻¹⁰³·¹ relative. Bounded by
/// 2⁻¹⁰³.
const P1_PRODUCT: f64 = neg_pow2(103);

/// Underflow in the tiny inputs that take the fast path, as for `log2p1`:
/// under 100 operations each off by at most 2⁻¹⁰⁷⁴ from the analysis,
/// against a result of at least |x|·(1 − 2⁻⁸)·log₁₀e ≥ 2⁻⁹⁶¹·³: below
/// 2⁻¹⁰⁶. The product's exact head is at least 2⁻⁹⁶¹·³, above
/// `two_product`'s 2⁻⁹⁶⁹ floor. Bounded by 2⁻¹⁰⁵.
const UNDERFLOW: f64 = neg_pow2(105);

/// The fast path's relative error on either branch.
const LOG10P1_FAST_TOTAL: f64 = P1_KERNEL + P1_CONSTANT + P1_PRODUCT + UNDERFLOW;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const LOG10P1_FAST_BUDGET_HOLDS: () = assert!(LOG10P1_FAST_TOTAL * SUM_SLACK <= LOG10P1_FAST_REL);

/// Accurate small branch: `log1p`'s degree-26 series on x (its
/// `ACC_SMALL_TOTAL`), then the product by log₁₀e at 192 bits (2⁻¹⁹²
/// relative), truncated by at most 2⁻¹⁹¹ of itself.
const ACC_SMALL: f64 = ACC_SMALL_TOTAL + neg_pow2(190);

/// Accurate general branch: u = 1 + x truncated by at most 2⁻¹⁹¹ of u (only
/// for |x| ≥ 2¹³⁸, where |log₁₀ u| > 41), under 2⁻¹⁹⁶ relative; the
/// reduction's product m·rⱼ of a 192-bit u truncated by at most 2⁻¹⁹¹ of
/// itself (exact when rⱼ = 1), which moves log₁₀ u by under 2⁻¹⁹²
/// absolute (log.rs's `LOG_ACC_Z` times log₁₀e) against
/// |log₁₀ u| ≥ 2⁻⁸·log₁₀e where rⱼ ≠ 1: under 2⁻¹⁸²·⁸; and `log10`'s own
/// 192-bit total, derived for an exact z, otherwise unchanged.
const ACC_GENERAL: f64 = neg_pow2(196) + neg_pow2(182) + L10_ACCURATE_TOTAL;

/// The accurate path's relative error before its one rounding.
const LOG10P1_ACCURATE_TOTAL: f64 = if ACC_SMALL > ACC_GENERAL {
    ACC_SMALL
} else {
    ACC_GENERAL
};
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const LOG10P1_ACCURATE_BUDGET_HOLDS: () =
    assert!(LOG10P1_ACCURATE_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for the data: its largest run is 68, which needs
/// 2^−(54 + 68 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const LOG10P1_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 68 + 1));

// ===========================================================================
// The function
// ===========================================================================

/// `log₁₀(1 + x)`.
#[must_use]
pub const fn log10p1(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if bits == 0xBFF0_0000_0000_0000 {
        return f64::NEG_INFINITY; // log10p1(−1) = −∞
    }
    if bits > 0xBFF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // x < −1, −∞ included
    }
    if abs == 0x7FF0_0000_0000_0000 {
        return f64::INFINITY;
    }
    if abs == 0 {
        return x; // log10p1(±0) = ±0
    }
    if let Some(k) = log10p1_exact(x) {
        return k;
    }
    if abs < t::X_SCALE.to_bits() {
        return log10p1_wide(x).to_f64(); // the tiny band, subnormal results included
    }
    if let Some(r) = log10p1_fast(x) {
        return r;
    }
    log10p1_wide(x).to_f64()
}

/// The exact cases: `Some(k)` when 1 + x = 10ᵏ exactly (k in [1, 15]), by
/// `two_sum` and a lookup of 10ᵏ by its exponent in `exp10`'s exact table;
/// else `None`. x is finite, nonzero, and above −1.
#[inline]
const fn log10p1_exact(x: f64) -> Option<f64> {
    let (uh, ul) = two_sum(1.0, x);
    if ul != 0.0 {
        return None;
    }
    let ub = uh.to_bits();
    let field = (ub >> 52) as i32 - 1023;
    if field >= 1 && field <= 73 {
        let k = t10::EXP_TO_K[field as usize];
        if k > 0 && ub == te::TEN_POW[k as usize].to_bits() {
            return Some(k as f64);
        }
    }
    None
}

/// The fast path: log1p(x) as a double-double by `log1p`'s own two
/// branches, times log₁₀e, and Ziv's test.
#[inline]
const fn log10p1_fast(x: f64) -> Option<f64> {
    let log10e = Dd {
        hi: t10::LOG10E_HI,
        lo: t10::LOG10E_LO,
    };
    if x > -tl::LOG1P_SMALL && x < tl::LOG1P_SMALL {
        let s = log1p_series_dd(Dd::from_f64(x));
        return round_dd(log10e.mul(s), LOG10P1_FAST_REL);
    }
    // 1 + x exactly as uh + ul; x > −1, so uh > 0.
    let (uh, ul) = two_sum(1.0, x);
    let l = log_kernel_dd(uh).add_f64(ul / uh);
    round_dd(log10e.mul(l), LOG10P1_FAST_REL)
}

/// log₁₀(1 + x) in the 192-bit number, before the final rounding, within
/// `LOG10P1_ACCURATE_TOTAL` relative.
#[inline]
const fn log10p1_wide(x: f64) -> Wide {
    if x > -tl::LOG1P_SMALL && x < tl::LOG1P_SMALL {
        return t10::LOG10E_WIDE.mul(log1p_series_wide(Wide::from_f64(x)));
    }
    log10_kernel_wide(Wide::from_f64(1.0).add(Wide::from_f64(x)))
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::super::log2p1_log10p1_tables as t;
    use super::{LOG10P1_ACCURATE_TOTAL, log10p1, log10p1_exact, log10p1_fast, log10p1_wide};

    /// 2^k as a double, for |k| ≤ 1022.
    fn pow2(k: i32) -> f64 {
        f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
    }

    /// The exact cases agree with the accurate kernel, and their neighbors
    /// are not exact.
    #[test]
    fn log10p1_exact_cases_match_the_kernel() {
        let mut p = 1.0_f64;
        for k in 1..=15_i32 {
            p *= 10.0; // exact: 10^k < 2^53
            let x = p - 1.0;
            let got = log10p1_exact(x).expect("an exact case");
            assert_eq!(got.to_bits(), f64::from(k).to_bits(), "1 + x = 10^{k}");
            assert_eq!(
                log10p1_wide(x).to_f64().to_bits(),
                got.to_bits(),
                "the kernel at 10^{k} − 1"
            );
            for y in [
                f64::from_bits(x.to_bits() + 1),
                f64::from_bits(x.to_bits() - 1),
            ] {
                assert!(log10p1_exact(y).is_none(), "{y:e} is not exact");
            }
        }
        // 10^16 is a double, but 10^16 − 1 is not: no exact case there.
        assert!(log10p1_exact(1.0e16).is_none());
        assert!(log10p1_exact(1.0e16 - 2.0).is_none());
    }

    /// The accurate path alone against the generated 192-bit references, to
    /// 2⁻¹⁷⁵, as for `log2p1` (the path within 2⁻¹⁷⁷, asserted).
    #[test]
    fn log10p1_accurate_path_matches_the_reference_values() {
        assert!(
            LOG10P1_ACCURATE_TOTAL <= pow2(-177),
            "the accurate budget no longer fits the tolerance's derivation"
        );
        for (&x, want) in t::LOG10P1_REF_ARGS.iter().zip(t::LOG10P1_REF_VALUES.iter()) {
            let d = log10p1_wide(x).sub(*want);
            assert!(
                d.is_zero() || d.exp <= want.exp - 176,
                "accurate log10p1 at {x:e}: difference 2^{} against 2^{}",
                d.exp,
                want.exp
            );
        }
    }

    /// The hardest cases evaluated **through the accurate path alone**.
    #[test]
    fn log10p1_accurate_path_alone_decides_the_hard_cases() {
        for &(x, want) in &LOG10P1_HARD {
            let got = log10p1_wide(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "accurate log10p1 at {x:#018X}");
        }
    }

    /// The fast path against the accurate path, on seeded inputs over every
    /// band and across the seams at `X_SCALE` and 2⁻⁸.
    #[test]
    fn log10p1_fast_path_agrees_with_the_accurate_path() {
        let mut declined = 0_u32;
        let mut total = 0_u32;
        let mut check = |x: f64| {
            let want = log10p1_wide(x).to_f64();
            total += 1;
            match log10p1_fast(x) {
                Some(r) => assert_eq!(r.to_bits(), want.to_bits(), "log10p1 at {x:e}"),
                None => declined += 1,
            }
        };
        for seam in [t::X_SCALE.to_bits(), 0x3F70_0000_0000_0000] {
            for k in 0..=64_u64 {
                let b = seam - 32 + k;
                check(f64::from_bits(b));
                check(-f64::from_bits(b));
            }
        }
        let mut state = 0x5EED_0000_0000_0060_u64;
        for i in 0..20_000_u32 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let frac = state >> 12;
            let x = match i % 3 {
                0 => f64::from_bits((63 + state % 951) << 52 | frac | (state & 1) << 63),
                1 => -f64::from_bits(0x3FE0_0000_0000_0000 | frac),
                _ => f64::from_bits((1015 + state % 1031) << 52 | frac),
            };
            if x > -1.0 && x.is_finite() && log10p1_exact(x).is_none() {
                check(x);
            }
        }
        assert!(declined * 16 < total, "declined {declined} of {total}");
    }

    /// The tiny band is routed to the accurate path, and the analytic cases
    /// ±2⁻¹⁰⁷⁴ and ±2⁻¹⁰⁷³ give ±0 and ±2⁻¹⁰⁷⁴.
    #[test]
    fn log10p1_tiny_band_takes_the_accurate_path() {
        for b in [
            t::X_SCALE.to_bits() - 1,
            3,
            0x0000_2CED_101D_BC14,
            0x0010_0000_0000_0000,
        ] {
            let x = f64::from_bits(b);
            for s in [x, -x] {
                assert_eq!(log10p1(s).to_bits(), log10p1_wide(s).to_f64().to_bits());
            }
        }

        // 8,192 seeded inputs with magnitudes log-uniform from 2^-1074 to
        // 2^-1020, both signs: the public function is the accurate path's
        // rounding (the fast path would round these on the subnormal grid
        // from products that have lost their low words).
        let mut state = 0x5EED_0000_0000_1059_u64;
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
                ((e - 51) << 52) | (next() & 0x000F_FFFF_FFFF_FFFF)
            };
            let x = f64::from_bits(bits | ((r >> 63) << 63));
            assert_eq!(
                log10p1(x).to_bits(),
                log10p1_wide(x).to_f64().to_bits(),
                "log10p1({x:e})"
            );
        }
        assert_eq!(log10p1(f64::from_bits(1)).to_bits(), 0);
        assert_eq!(log10p1(-f64::from_bits(1)).to_bits(), 1 << 63);
        assert_eq!(log10p1(f64::from_bits(2)).to_bits(), 1);
        assert_eq!(log10p1(-f64::from_bits(2)).to_bits(), 1 << 63 | 1);
    }

    /// The fraction of each band's inputs that the fast path declines, so
    /// that reach the accurate path, on a seeded sample of 16,384 per band:
    /// each stays under a ceiling of 1/128 (the measured figures are in the
    /// installation record).
    #[test]
    fn log10p1_accurate_path_fraction_per_band() {
        let mut state = 0x5EED_0000_0000_0F60_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        // (name, kind, lo, hi): kind 1 log-uniform magnitude 2^lo..2^hi with
        // a random sign, 2 log-uniform positive, 0 uniform on [lo, hi].
        let bands: [(&str, u8, f64, f64); 6] = [
            ("tiny, 2^-960 to 2^-60", 1, -960.0, -60.0),
            ("small, 2^-60 to 2^-9", 1, -60.0, -9.0),
            ("the 2^-8 seam", 3, 0.0, 0.0),
            ("near -1, (-1, -0.5)", 0, -1.0, -0.5),
            ("moderate, (-0.5, 16)", 0, -0.5, 16.0),
            ("large, 2^4 to 2^1023", 2, 4.0, 1023.0),
        ];
        let mut counts = [0_u32; 6];
        let n = 16_384_u32;
        for (i, &(_, kind, lo, hi)) in bands.iter().enumerate() {
            for _ in 0..n {
                let r = next();
                #[allow(clippy::cast_precision_loss, reason = "a 53-bit draw converts exactly")]
                let u = (r >> 11) as f64 / 9_007_199_254_740_992.0;
                let sign = if r & 1 == 0 { 1.0 } else { -1.0 };
                #[allow(
                    clippy::cast_possible_truncation,
                    reason = "the exponent is within ±1023"
                )]
                let x = match kind {
                    1 => sign * pow2((lo + (hi - lo) * u) as i32) * (1.0 + u),
                    2 => pow2((lo + (hi - lo) * u) as i32) * (1.0 + u),
                    3 => sign * pow2(-8) * (0.999 + 0.002 * u),
                    _ => lo + (hi - lo) * u,
                };
                if x <= -1.0 || !x.is_finite() || log10p1_exact(x).is_some() {
                    continue;
                }
                if log10p1_fast(x).is_none() {
                    counts[i] += 1;
                }
            }
        }
        for (i, &(band, ..)) in bands.iter().enumerate() {
            assert!(
                counts[i] * 128 < n,
                "log10p1: {band}: {} of {n}; all {counts:?}",
                counts[i]
            );
        }
    }

    /// The hard cases the accurate-path self-check runs: (input, log10p1).
    static LOG10P1_HARD: [(u64, u64); 13] = [
        (0x5ACE_12D6_6744_FF81, 0x4060_2D4F_5372_9E45), // run 68, the data's maximum
        (0x403B_E41D_8FA6_65FA, 0x3FF7_5F49_C6AD_3BAD), // run 66
        (0xBFE6_C13E_386E_97B0, 0xBFE1_416C_72A5_88A6), // run 65, x < 0
        (0x3FFE_39C8_E5D7_0990, 0x3FDD_7D27_1AB4_EEB4), // run 64
        (0x0000_CEE4_5A2B_3239, 0x0000_59DA_203B_7828), // run 56, a subnormal result
        (0x0001_9DC8_B456_6472, 0x0000_B3B4_4076_F050), // run 55, a subnormal result
        (0x0032_9684_19E1_831F, 0x0020_2531_CAAF_9730), // the search's deepest, lowest binade
        (0x9C82_9684_19E1_831F, 0x9C70_2531_CAAF_9730), // the same, a middle binade, x < 0
        (0x38E3_6568_740C_B558, 0x38D0_D8E6_0B26_8780), // a run-50 significand at e0
        (0xB90D_181C_AE13_1004, 0xB8F9_4559_10B9_CB40), // the search's deepest explicit input
        (0x390F_FD32_75EA_B29A, 0x38FB_C90B_D5F9_0F90), // the search's largest explicit input
        (0xBFEF_FFFF_FFFF_FFFF, 0xC02F_E8BF_FD88_220E), // the double next to -1
        (0x7FEF_FFFF_FFFF_FFFF, 0x4073_4413_509F_79FF), // MAX
    ];
}
