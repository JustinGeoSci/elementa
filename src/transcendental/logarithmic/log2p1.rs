// src/transcendental/logarithmic/log2p1.rs

//! `log2p1(x) = log₂(1 + x)`, correctly rounded over the whole domain,
//! accurate near zero where a naive `log2(1 + x)` would lose every
//! significant bit of x.
//!
//! # Method (Ziv's two steps, on `log1p`'s kernels)
//!
//! log₂(1 + x) = log1p(x)/ln 2 (`log2p1` is IEEE 754-2019 Table 9.1,
//! p. 59). The fast path forms log1p(x) as a double-double exactly as
//! `log1p`'s own fast path does, through the same shared kernels, and
//! multiplies it by 1/ln 2 as the double-double pair `INVLN2_HI` +
//! `INVLN2_LO`:
//!
//! - **|x| < 2⁻⁸:** the shared series x − x²/2 + x³/3 + x⁴·(⋯) on x itself
//!   (`log1p_series_dd`), so x enters exactly and relative precision holds
//!   for tiny x.
//! - **Otherwise:** u = 1 + x by `two_sum`, exact as uₕ + uₗ, then
//!   log uₕ + c with c = uₗ/uₕ, from the shared `log_kernel_dd`.
//!
//! A product by a constant adds relative errors, so nothing here cancels:
//! the total is `log1p`'s own proven figure, the constant's and the
//! product's. Ziv's test with ε = 2⁻⁶³ decides.
//!
//! The accurate path sums the degree-26 series in the 192-bit number for
//! |x| < 2⁻⁸ and multiplies by 1/ln 2 at 192 bits; otherwise it forms
//! u = 1 + x at 192 bits (exact for |x| < 2¹³⁸, truncated by at most 2⁻¹⁹¹
//! of u above) and evaluates log₂ u = e + (1/ln 2)·s with `log2`'s own
//! 192-bit kernel, which keeps the exponent e exact. It rounds once, at
//! subnormal precision where the result is subnormal.
//!
//! # Correct rounding
//!
//! An accepted fast-path result is correctly rounded: its bound is
//! rigorous and the test exact. The accurate path is within 2⁻¹⁶⁷ relative
//! of log₂(1 + x). On each range below every value is farther than that
//! from every breakpoint at the result's own precision, since the stated
//! *m* (identical bits after the rounding bit) is at most
//! `LOG2P1_DATA_RUN`, so the margin is at least 2^−(54 + m + 1), and the
//! single rounding is correct.
//!
//! - **(−1, −2⁻¹⁰⁶] ∪ [2⁻¹⁰⁶, 2¹⁰²⁴), other than the exact and intercepted
//!   inputs below:** CORE-MATH's `log2p1.wc` (commit `48b66d27`), lines
//!   40–42: every input with at least 43 identical bits after the rounding
//!   bit is listed, from a finished `BaCSeL` search (`-m 44`). Leaving out
//!   the powers of two from 2⁴⁹ up, which are intercepted, the deepest
//!   listed input has 61 identical bits (`LOG2P1_DATA_RUN`), at
//!   x = −0x1.005fba61a5614p−85.
//! - **Positive subnormal results:** the same file, lines 1262066–1262068,
//!   at most 54 identical bits at the result's subnormal precision.
//! - **0x0.b17217f7d1cf8p−1022 ≤ |x| < 2⁻¹⁰⁶, both signs:** a complete search
//!   of that range, both signs, concluded 2026-12-06, using Lefèvre's linear
//!   algorithm (Handbook of Floating-Point Arithmetic, 2010, §12.4.5,
//!   Algorithm 12.1, pp. 436–442), listed every input with at least 43
//!   identical bits after the rounding bit; the deepest has 52.
//! - **Negative x with a subnormal result, by odd symmetry.** Write
//!   g(x) = log₂(1 + x). Then g(x) + g(−x) = log₂(1 − x²), which lies in
//!   (−2x²/ln 2, 0) for 0 < x < 2⁻¹⁰²¹, so g(−x) = −g(x) − η with
//!   0 < η < 2⁻²⁰⁴¹. Rounding to nearest is odd and the breakpoints at every
//!   precision, subnormal included, are symmetric about 0. Each positive
//!   g(x) here is backed by the two rows above (54 bits for a subnormal
//!   result, 52 where it is normal), so it lies at least 2⁻¹¹²⁹ from every
//!   breakpoint; η is far smaller, so RN(g(−x)) = −RN(g(x)), and g(−x)'s run
//!   is g(x)'s, or one more at most, inside the accurate path's reach. The
//!   general path handles negative x directly; the symmetry is part of the
//!   proof, not a code path.
//!
//! What the data leaves out is closed here:
//!
//! - **Exact cases, 1 + x = 2ᵏ, k in [−53, 53], k ≠ 0.** log₂(1 + x) is
//!   rational only when 1 + x is a power of two (unique factorization), and
//!   then it is the integer k. 1 + x = 2ᵏ with x a double needs
//!   −53 ≤ k ≤ 53 (2⁵⁴ − 1 and 2⁻⁵⁴ − 1 are not doubles). The test is exact:
//!   `two_sum` gives 1 + x as uₕ + uₗ, and the case holds exactly when uₗ = 0
//!   and uₕ is a power of two other than 1. Every other input gives an
//!   irrational value, never a double or a midpoint.
//! - **Powers of two from 2⁴⁹ up (`LOG2P1_X_K0`).** For x = 2ᵏ,
//!   log₂(1 + x) = k + δ with 0 < δ = log₂(1 + 2⁻ᵏ) < 2⁻ᵏ/ln 2. From k = 49,
//!   δ is below half an ulp of k (ulp(k) = 2⁻⁴⁷ for k in [32, 64), and
//!   2⁻⁴⁹/ln 2 < 2⁻⁴⁸), so the result is k; δ falls and ulp(k) grows with k,
//!   so the same holds for every larger k, and at k = 48 it fails (δ ≈
//!   1.44·2⁻⁴⁸ is above half of ulp(48) = 2⁻⁴⁷). The runs after the rounding
//!   bit at these inputs grow about one bit per k, to 978 at k = 1023. They
//!   are runs toward the double k (the rounding bit is 0 and the bits after
//!   it are 0), not toward a midpoint, so either path, asked directly, still
//!   returns k; but they lie far outside the run bound on which the accurate
//!   path's argument rests, so the interception takes these inputs out of
//!   that argument, and returns k without evaluating.
//! - **|x| < 0x0.b17217f7d1cf8p−1022 not covered above** is the subnormal-
//!   result range, covered by the two subnormal rows.
//!
//! # The tiny band takes the accurate path
//!
//! Below `X_SCALE` = 2⁻⁹⁶⁰ every input goes to the accurate path, as for
//! `exp2m1`: there a product formed in the fast path could fall under
//! `two_product`'s exactness floor 2⁻⁹⁶⁹. Every subnormal result lies
//! inside this band (it needs |x| < 2⁻¹⁰²²·ln 2), so the fast path only ever
//! rounds normal results, as Ziv's test assumes. From the band's edge up,
//! every intermediate the fast path forms is either normal or an absolute
//! rounding of at most 2⁻¹⁰⁷⁵ against a result of at least 2⁻⁹⁵⁹·⁵
//! (`UNDERFLOW`), and the test's error term rel·|hi| rounds at most twice by
//! 2⁻¹⁰⁷⁵, under 2⁻⁵¹ of itself, which its 2⁻⁴⁰ inflation absorbs.
//!
//! # Special values
//!
//! `log2p1(NaN)` and `log2p1(x)` for x < −1, −∞ included, are the canonical
//! NaN; `log2p1(−1) = −∞`; `log2p1(±0) = ±0` (sign kept);
//! `log2p1(+∞) = +∞` (N3220 F.10.3.16, p. 529).

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    reason = "the casts read an exponent field, in 0..2048, as an integer"
)]

use super::log::{log_kernel_dd, log1p_series_dd, log1p_series_wide};
use super::log_tables as tl;
use super::log1p::{ACC_SMALL_TOTAL, LOG1P_DD_TOTAL};
use super::log2::{L2_ACCURATE_TOTAL, log2_kernel_wide};
use super::log2_tables as t2;
use super::log2p1_log10p1_tables as t;
use crate::arith::dd::Dd;
use crate::arith::eft::two_sum;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms, each a rigorous bound derived in its
// doc comment; the polynomial terms are inside log1p's and log2's exported
// totals, which this function reuses on the same arguments. Each stated
// total is checked at compile time against the sum of its terms, scaled by
// SUM_SLACK as every budget in this tier is.

/// The fast path's stated relative bound, the ε the rounding test uses on
/// both branches.
const LOG2P1_FAST_REL: f64 = neg_pow2(63);

/// log1p(x) as a double-double, relative to log1p(x): the small branch is
/// `log1p`'s small branch (the shared series on x) and the general branch
/// is `log1p`'s general branch (`log_kernel_dd(uₕ)` plus c = uₗ/uₕ), each
/// evaluated exactly as `log1p` evaluates it. Their totals are `log1p`'s
/// `SMALL_TOTAL` and `GENERAL_TOTAL`, and `LOG1P_DD_TOTAL` is at least the
/// larger of the two (it is their maximum, the general one raised by the
/// formation of a double-double u), so it bounds both.
const P1_KERNEL: f64 = LOG1P_DD_TOTAL;

/// The constant: `INVLN2_HI` + `INVLN2_LO` is within 2⁻¹⁰⁶ relative of
/// 1/ln 2, which reaches the product relatively. Bounded by 2⁻¹⁰⁵.
const P1_CONSTANT: f64 = neg_pow2(105);

/// The double-double product, at most 7u² < 2⁻¹⁰³·¹ relative
/// (`Dd::mul`'s bound). Bounded by 2⁻¹⁰³.
const P1_PRODUCT: f64 = neg_pow2(103);

/// Underflow in the tiny inputs that take the fast path, `X_SCALE` ≤ |x| <
/// 2⁻⁸. The analysis of each operation above assumes no underflow. In the
/// series on a tiny x, x², x³, x⁴, and their error terms may fall below
/// 2⁻¹⁰²², where each operation is off from that analysis by at most the
/// subnormal spacing, 2⁻¹⁰⁷⁴; the series and the product perform under 100
/// operations, and the result is at least |x|·(1 − 2⁻⁸)/ln 2 > 2⁻⁹⁵⁹·⁵
/// (log1p(x) ≥ |x|·(1 − 2⁻⁸) in magnitude on either side): under
/// 100·2⁻¹⁰⁷⁴ against 2⁻⁹⁵⁹·⁵, below 2⁻¹⁰⁷·⁸. The product's exact head
/// INVLN2·s is at least 2⁻⁹⁵⁹·⁵, above `two_product`'s 2⁻⁹⁶⁹ floor. Bounded
/// by 2⁻¹⁰⁶.
const UNDERFLOW: f64 = neg_pow2(106);

/// The fast path's relative error on either branch.
const LOG2P1_FAST_TOTAL: f64 = P1_KERNEL + P1_CONSTANT + P1_PRODUCT + UNDERFLOW;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const LOG2P1_FAST_BUDGET_HOLDS: () = assert!(LOG2P1_FAST_TOTAL * SUM_SLACK <= LOG2P1_FAST_REL);

/// Accurate small branch: `log1p`'s degree-26 series on x (its
/// `ACC_SMALL_TOTAL`, relative), then the product by 1/ln 2 at 192 bits,
/// rounded to nearest (2⁻¹⁹² relative), which truncates by at most 2⁻¹⁹¹ of
/// itself: under `ACC_SMALL_TOTAL` + 2⁻¹⁹⁰. The number's exponent never
/// underflows, so this holds down to the least subnormal x.
const ACC_SMALL: f64 = ACC_SMALL_TOTAL + neg_pow2(190);

/// Accurate general branch: u = 1 + x truncated by at most 2⁻¹⁹¹ of u (only
/// for |x| ≥ 2¹³⁸, where |log₂ u| > 138), under 2⁻¹⁹⁶ relative; the
/// reduction's product m·rⱼ of a 192-bit u truncated by at most 2⁻¹⁹¹ of
/// itself (exact when rⱼ = 1), which moves log1p(z) by under 2⁻¹⁹⁰·⁸
/// absolute (log.rs's `LOG_ACC_Z`), so log₂ u by under 2⁻¹⁹⁰·² against
/// |log₂ u| ≥ 2⁻⁸/ln 2 where rⱼ ≠ 1: under 2⁻¹⁸²·⁷; and `log2`'s own 192-bit
/// total, derived for an exact z, otherwise unchanged.
const ACC_GENERAL: f64 = neg_pow2(196) + neg_pow2(182) + L2_ACCURATE_TOTAL;

/// The accurate path's relative error before its one rounding.
const LOG2P1_ACCURATE_TOTAL: f64 = if ACC_SMALL > ACC_GENERAL {
    ACC_SMALL
} else {
    ACC_GENERAL
};
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const LOG2P1_ACCURATE_BUDGET_HOLDS: () =
    assert!(LOG2P1_ACCURATE_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The largest run of identical bits after the rounding bit among
/// `log2p1.wc`'s listed inputs in lines 40–42's domain, the intercepted
/// powers of two left out: 61, at x = −0x1.005fba61a5614p−85. The subnormal
/// rows (54) and the search (52) ask for less.
pub(in crate::transcendental) const LOG2P1_DATA_RUN: u64 = 61;

/// The target suffices for the data: 2^−(54 + m + 1) with m =
/// `LOG2P1_DATA_RUN`.
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const LOG2P1_TARGET_COVERS_THE_DATA: () =
    assert!(ACCURATE_TARGET <= neg_pow2(54 + LOG2P1_DATA_RUN + 1));

// ===========================================================================
// The function
// ===========================================================================

/// `log₂(1 + x)`.
#[must_use]
pub const fn log2p1(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if bits == 0xBFF0_0000_0000_0000 {
        return f64::NEG_INFINITY; // log2p1(−1) = −∞
    }
    if bits > 0xBFF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // x < −1, −∞ included
    }
    if abs == 0x7FF0_0000_0000_0000 {
        return f64::INFINITY;
    }
    if abs == 0 {
        return x; // log2p1(±0) = ±0
    }
    if let Some(k) = log2p1_exact(x) {
        return k;
    }
    if abs < t::X_SCALE.to_bits() {
        return log2p1_wide(x).to_f64(); // the tiny band, subnormal results included
    }
    if let Some(r) = log2p1_fast(x) {
        return r;
    }
    log2p1_wide(x).to_f64()
}

/// The exact cases and the interception: `Some(k)` when 1 + x = 2ᵏ exactly
/// (k in [−53, 53], k ≠ 0), or when x = 2ᵏ with 2ᵏ ≥ `LOG2P1_X_K0`, where the
/// value rounds to k; else `None`. x is finite, nonzero, and above −1.
#[inline]
const fn log2p1_exact(x: f64) -> Option<f64> {
    let bits = x.to_bits();
    if bits.trailing_zeros() >= 52
        && bits >= t::LOG2P1_X_K0.to_bits()
        && bits < 0x7FF0_0000_0000_0000
    {
        // x = 2^k, k ≥ K₀: a positive power of two (the sign bit is clear).
        return Some(((bits >> 52) as i32 - 1023) as f64);
    }
    // 1 + x exactly as uh + ul; x > −1, so uh > 0.
    let (uh, ul) = two_sum(1.0, x);
    let ub = uh.to_bits();
    if ul == 0.0 && ub.trailing_zeros() >= 52 && ub != 0x3FF0_0000_0000_0000 {
        // uh = 2^k is normal: 1 + x ≥ 2⁻⁵³ whenever it is exact.
        return Some(((ub >> 52) as i32 - 1023) as f64);
    }
    None
}

/// The fast path: log1p(x) as a double-double by `log1p`'s own two
/// branches, times 1/ln 2, and Ziv's test.
#[inline]
const fn log2p1_fast(x: f64) -> Option<f64> {
    let invln2 = Dd {
        hi: t2::INVLN2_HI,
        lo: t2::INVLN2_LO,
    };
    if x > -tl::LOG1P_SMALL && x < tl::LOG1P_SMALL {
        let s = log1p_series_dd(Dd::from_f64(x));
        return round_dd(invln2.mul(s), LOG2P1_FAST_REL);
    }
    // 1 + x exactly as uh + ul; x > −1, so uh > 0.
    let (uh, ul) = two_sum(1.0, x);
    let l = log_kernel_dd(uh).add_f64(ul / uh);
    round_dd(invln2.mul(l), LOG2P1_FAST_REL)
}

/// log₂(1 + x) in the 192-bit number, before the final rounding, within
/// `LOG2P1_ACCURATE_TOTAL` relative.
#[inline]
pub(in crate::transcendental) const fn log2p1_wide(x: f64) -> Wide {
    if x > -tl::LOG1P_SMALL && x < tl::LOG1P_SMALL {
        return t2::INVLN2_WIDE.mul(log1p_series_wide(Wide::from_f64(x)));
    }
    log2_kernel_wide(Wide::from_f64(1.0).add(Wide::from_f64(x)))
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::super::log2p1_log10p1_tables as t;
    use super::{LOG2P1_ACCURATE_TOTAL, log2p1, log2p1_exact, log2p1_fast, log2p1_wide};
    use crate::transcendental::exponential::exp2m1::exp2m1_wide;

    /// 2^k as a double, for |k| ≤ 1022.
    fn pow2(k: i32) -> f64 {
        f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
    }

    /// The exact cases and the interception agree with the accurate kernel
    /// wherever it can decide them, and the interception starts exactly at
    /// K₀: 2^(K₀−1) is not intercepted and does not round to K₀ − 1.
    #[test]
    fn log2p1_exact_cases_and_interception_match_the_kernel() {
        for k in -53..=53_i32 {
            if k == 0 {
                continue;
            }
            let x = pow2(k) - 1.0; // exact for |k| ≤ 53
            let got = log2p1_exact(x).expect("an exact case");
            assert_eq!(got.to_bits(), f64::from(k).to_bits(), "1 + x = 2^{k}");
            assert_eq!(
                log2p1_wide(x).to_f64().to_bits(),
                got.to_bits(),
                "the kernel at 2^{k} − 1"
            );
            for y in [
                f64::from_bits(x.to_bits() + 1),
                f64::from_bits(x.to_bits() - 1),
            ] {
                // Near −1 a neighbor can itself be 2^j − 1 (1 + y exact by
                // Sterbenz's lemma); every other neighbor is not exact.
                let u = 1.0 + y;
                let own_case = ((u - 1.0).to_bits() == y.to_bits()
                    && u.to_bits().trailing_zeros() >= 52)
                    || (y.to_bits().trailing_zeros() >= 52 && y >= t::LOG2P1_X_K0);
                if y > -1.0 && y.to_bits() << 1 != 0 && !own_case {
                    assert!(log2p1_exact(y).is_none(), "{y:e} is not exact");
                }
            }
        }
        let k0 = (t::LOG2P1_X_K0.to_bits() >> 52) as i32 - 1023;
        assert_eq!(k0, 49, "K₀ as generated");
        for k in k0..=1023 {
            let x = f64::from_bits(u64::try_from(1023 + k).expect("normal") << 52);
            assert_eq!(log2p1_exact(x), Some(f64::from(k)), "x = 2^{k}");
        }
        // Below K₀ the kernel decides, and 2^(K₀−1) does not round to K₀ − 1.
        let below = pow2(k0 - 1);
        assert!(log2p1_exact(below).is_none());
        let v = log2p1_wide(below).to_f64();
        assert_ne!(v.to_bits(), f64::from(k0 - 1).to_bits());
        assert_eq!(log2p1(below).to_bits(), v.to_bits());
        // At K₀ the kernel agrees with the interception (its run is short).
        assert_eq!(
            log2p1_wide(pow2(k0)).to_f64().to_bits(),
            f64::from(k0).to_bits()
        );
    }

    /// At the intercepted inputs the run after the rounding bit is toward
    /// the double k, not a midpoint: log₂(1 + 2ᵏ) = k + δ with 0 < δ tiny.
    /// Both paths, asked directly, return k there (an enclosure narrower
    /// than half an ulp of k cannot reach a midpoint), so the interception
    /// agrees with them; it exists because the run bound the accurate
    /// path's argument rests on does not cover these inputs. Negative powers
    /// of two are never intercepted.
    #[test]
    fn log2p1_interception_agrees_with_both_paths() {
        for k in [49_i32, 300, 1023] {
            let x = f64::from_bits(u64::try_from(1023 + k).expect("normal") << 52);
            let want = f64::from(k).to_bits();
            assert_eq!(log2p1(x).to_bits(), want);
            assert_eq!(log2p1_wide(x).to_f64().to_bits(), want);
            assert_eq!(log2p1_fast(x).map(f64::to_bits), Some(want));
        }
        for b in [
            0x8010_0000_0000_0000_u64,
            0xBC90_0000_0000_0000,
            0x8000_0000_0000_0001,
        ] {
            assert_eq!(log2p1_exact(f64::from_bits(b)), None, "{b:#018X}");
        }
    }

    /// The accurate path alone against the generated 192-bit references
    /// (mpmath at 400 bits, rounded to nearest, within 2⁻¹⁹¹): the path is
    /// within `LOG2P1_ACCURATE_TOTAL`, under 2⁻¹⁷⁷ (asserted), and the
    /// difference truncates by 2⁻¹⁹¹ of itself, so the two agree to under
    /// 2⁻¹⁷⁶·⁹; the check asks for 2⁻¹⁷⁵ (|d| < 2^(d.exp + 1)). The arguments put x on both branches and both sides.
    #[test]
    fn log2p1_accurate_path_matches_the_reference_values() {
        assert!(
            LOG2P1_ACCURATE_TOTAL <= pow2(-177),
            "the accurate budget no longer fits the tolerance's derivation"
        );
        for (&x, want) in t::LOG2P1_REF_ARGS.iter().zip(t::LOG2P1_REF_VALUES.iter()) {
            let d = log2p1_wide(x).sub(*want);
            assert!(
                d.is_zero() || d.exp <= want.exp - 176,
                "accurate log2p1 at {x:e}: difference 2^{} against 2^{}",
                d.exp,
                want.exp
            );
        }
    }

    /// The accurate path inverted: exp2m1's 192-bit value at y = log2p1(x)
    /// (as the 192-bit number, rounded to a double first, which moves y by
    /// under 2⁻⁵³ relative) must give back x to the precision that rounding
    /// leaves: |exp2m1(ŷ) − x| ≤ (1 + x)·ln 2·|ŷ − y| plus both kernels'
    /// bounds. Checked against 2⁻⁵⁰ relative to x on inputs where both
    /// kernels apply and the inverse is well conditioned.
    #[test]
    fn log2p1_accurate_path_inverts_exp2m1() {
        for x in [0.75, -0.375, 3.0e-3, -2.0e-5, 1.5, 7.0, 0.1] {
            let y = log2p1_wide(x).to_f64();
            let back = exp2m1_wide(y).to_f64();
            let rel = ((back - x) / x).abs();
            assert!(rel < pow2(-50), "exp2m1(log2p1({x})) = {back}, rel {rel:e}");
        }
    }

    /// The hardest cases evaluated **through the accurate path alone**:
    /// the deepest listed inputs of each range, a negated subnormal-result
    /// case, and the domain's ends.
    #[test]
    fn log2p1_accurate_path_alone_decides_the_hard_cases() {
        for &(x, want) in &LOG2P1_HARD {
            let got = log2p1_wide(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "accurate log2p1 at {x:#018X}");
        }
    }

    /// The fast path against the accurate path: on seeded inputs over every
    /// band and across the seams at `X_SCALE` and 2⁻⁸, every accepted fast
    /// result equals the accurate path's rounding. The tiny band below
    /// `X_SCALE` always takes the accurate path, so its subnormal results
    /// never meet the fast path.
    #[test]
    fn log2p1_fast_path_agrees_with_the_accurate_path() {
        let mut declined = 0_u32;
        let mut total = 0_u32;
        let mut check = |x: f64| {
            let want = log2p1_wide(x).to_f64();
            total += 1;
            match log2p1_fast(x) {
                Some(r) => assert_eq!(r.to_bits(), want.to_bits(), "log2p1 at {x:e}"),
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
        let mut state = 0x5EED_0000_0000_0059_u64;
        for i in 0..20_000_u32 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let frac = state >> 12;
            let x = match i % 3 {
                // Exponents 2^-960 .. 2^-9, both signs.
                0 => f64::from_bits((63 + state % 951) << 52 | frac | (state & 1) << 63),
                // (−1, −1/2]: the Sterbenz range of 1 + x.
                1 => -f64::from_bits(0x3FE0_0000_0000_0000 | frac),
                // Large: exponents 2^-8 .. 2^1023.
                _ => f64::from_bits((1015 + state % 1031) << 52 | frac),
            };
            if x > -1.0 && x.is_finite() && log2p1_exact(x).is_none() {
                check(x);
            }
        }
        assert!(declined * 16 < total, "declined {declined} of {total}");
    }

    /// The tiny band is routed to the accurate path: just below `X_SCALE` the
    /// result equals the accurate path's, and the subnormal results (|x| <
    /// 2⁻¹⁰²²·ln 2) come out subnormal with the right sign.
    #[test]
    fn log2p1_tiny_band_takes_the_accurate_path() {
        for b in [
            t::X_SCALE.to_bits() - 1,
            1,
            0x0007_F839_D162_B07F,
            0x0010_0000_0000_0000,
        ] {
            let x = f64::from_bits(b);
            for s in [x, -x] {
                assert_eq!(log2p1(s).to_bits(), log2p1_wide(s).to_f64().to_bits());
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
                log2p1(x).to_bits(),
                log2p1_wide(x).to_f64().to_bits(),
                "log2p1({x:e})"
            );
        }
        let r = log2p1(f64::from_bits(0x0008_0000_0000_0000));
        assert!(r > 0.0 && r < pow2(-1022), "a subnormal result");
        assert_eq!(
            log2p1(-f64::from_bits(0x0008_0000_0000_0000)).to_bits(),
            (-r).to_bits()
        );
    }

    /// The fraction of each band's inputs that the fast path declines, so
    /// that reach the accurate path, on a seeded sample of 16,384 per band:
    /// each stays under a ceiling of 1/128 (the measured figures are in the
    /// installation record).
    #[test]
    fn log2p1_accurate_path_fraction_per_band() {
        let mut state = 0x5EED_0000_0000_0F59_u64;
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
                if x <= -1.0 || !x.is_finite() || log2p1_exact(x).is_some() {
                    continue;
                }
                if log2p1_fast(x).is_none() {
                    counts[i] += 1;
                }
            }
        }
        for (i, &(band, ..)) in bands.iter().enumerate() {
            assert!(
                counts[i] * 128 < n,
                "log2p1: {band}: {} of {n}; all {counts:?}",
                counts[i]
            );
        }
    }

    /// The hard cases the accurate-path self-check runs: (input, log2p1).
    static LOG2P1_HARD: [(u64, u64); 14] = [
        (0xBAA0_05FB_A61A_5614, 0xBAA7_1DE9_18ED_E72E), // run 61, the data's maximum
        (0xBF8D_29D4_2345_8C99, 0xBF95_302B_527B_D073), // run 59
        (0x44EE_499F_19EC_C9FB, 0x4053_FAEC_013D_FEAC), // run 59, large x
        (0x0002_C316_A144_59D8, 0x0003_FC1C_E8B1_583F), // run 54, a subnormal result
        (0x0005_862D_4288_B3B0, 0x0007_F839_D162_B07F), // run 53, a subnormal result
        (0x8002_C316_A144_59D8, 0x8003_FC1C_E8B1_583F), // the run-54 case negated
        (0x8005_862D_4288_B3B0, 0x8007_F839_D162_B07F), // the run-53 case negated
        (0x001B_9EE2_4CAB_8270, 0x0023_EC90_8B76_B93D), // the search's deepest, lowest binade
        (0x9C7B_9EE2_4CAB_8270, 0x9C83_EC90_8B76_B93D), // the same, a middle binade, x < 0
        (0x38E0_9287_C79A_1B10, 0x38E7_E8AD_7428_117D), // a run-51 significand at e0
        (0xB94B_9EE2_4CAB_8270, 0xB953_EC90_8B76_B93D), // the search's deepest explicit input
        (0x394F_FFC0_4585_2442, 0x3957_1519_6CC2_A531), // the search's largest explicit input
        (0x42F0_0000_0000_0000, 0x4048_0000_0000_0001), // 2^48, just below the interception
        (0x7FEF_FFFF_FFFF_FFFF, 0x4090_0000_0000_0000), // MAX
    ];
}
