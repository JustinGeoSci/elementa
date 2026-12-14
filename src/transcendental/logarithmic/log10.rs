// src/transcendental/logarithmic/log10.rs

//! The base-10 logarithm `log10(x) = log₁₀ x`, correctly rounded over the
//! whole domain.
//!
//! # Method (Ziv's two steps, on `log`'s kernel parts)
//!
//! `log`'s reduction gives x = 2ᵉ·m with s = −log rⱼ + log1p(z) and
//! log x = e·ln 2 + s ([`log_parts_dd`]; `log10` is IEEE 754-2019
//! Table 9.1, p. 59). Dividing by ln 10,
//!
//! ```text
//! log₁₀ x = e·log₁₀2 + log₁₀e · s,
//! ```
//!
//! with log₁₀2 split as `L10_HI` + `L10_LO` so that e·`L10_HI` is exact
//! for every |e| ≤ 1076 (`L10_HI` has 42 significant bits), exactly as
//! `log` splits ln 2. Only s, at most ln √2 ≈ 0.347 in magnitude, is
//! multiplied by an inexact constant, so the error that scales with |e| is
//! set by the split's tail alone.
//!
//! **No harmful cancellation**, by `log`'s own argument restated for this
//! combination: for e ≠ 0, |s| ≤ ln √2 and |e·ln 2| ≥ ln 2, so
//! |log₁₀ x| ≥ (ln 2 − ln √2)·log₁₀e > 0.15, and an absolute error against
//! the operands' sizes stays relative within a factor of 4 (the operands'
//! magnitudes sum to at most (|e| ln 2 + 0.35)·log₁₀e against
//! |e| ln 2/2·log₁₀e). For e = 0 and rⱼ = 1 (x within the two table
//! entries around 1), s is the series on the exact z = x − 1 with full
//! relative precision, and the product by log₁₀e keeps it. For e = 0 and
//! rⱼ ≠ 1, |s| = |log m| ≥ 2⁻⁸ (as in log.rs) and log₁₀ x = log₁₀e·s, so
//! errors relative to s map one to one.
//!
//! # Correct rounding
//!
//! The fast path's bound is rigorous and its test is exact, so an accepted
//! result is correctly rounded. The accurate path is within 2⁻¹⁶⁷ relative
//! of log₁₀ x. The Handbook of Floating-Point Arithmetic (2010,
//! Table 12.12, p. 453) gives the worst cases over every positive double,
//! from 2⁻¹⁰⁷⁴: no log₁₀ x has more than 68 identical bits after the
//! rounding bit, so the true value is more than 2^−(54 + 68 + 1) relative
//! from every breakpoint and the single rounding is correct. There are no
//! gaps: results are never subnormal (the smallest nonzero |log₁₀ x| is
//! about 2⁻⁵⁴·log₁₀e·2, at the doubles next to 1), and the only exact
//! cases are x = 10ᵏ for k = 0..=22: log₁₀ x = p/q would give xᵠ = 2ᵖ·5ᵖ,
//! so by unique factorization x = 10ᵐ with mq = p, and 10ᵐ is a double
//! only for 0 ≤ m ≤ 22 (5ᵐ needs at most 53 bits, and a negative power of
//! ten is not dyadic). They are intercepted below for speed, not
//! correctness: k is a double, not a
//! breakpoint, so the accurate path would round to it anyway.
//!
//! # Special values
//!
//! `log10(NaN)` and `log10(x)` for x < 0, −∞ included, are the canonical
//! NaN; `log10(±0) = −∞`; `log10(+∞) = +∞`; `log10(1) = +0` (N3220
//! F.10.3.12, p. 528).

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::cast_possible_wrap,
    reason = "every cast is the reduction's integer bookkeeping: e is in \
              ±1077, the exponent field is in 0..2048, and the exact-case \
              lookup's index is in 1..74; each bound is in the rustdoc"
)]

use super::log::{log_parts_dd, log_parts_wide};
use super::log_tables as tl;
use super::log10_tables as t;
use crate::arith::dd::Dd;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};
use crate::transcendental::exponential::exp10_tables as te;

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms, every one a rigorous bound derived
// in its doc comment, as in log.rs. The polynomial terms are log's
// machine-checked claims, reused unchanged: the parts come from log's own
// kernel on the same intervals. Errors relative to s (or absolute against
// the operands) are converted to errors relative to log₁₀ x by the
// cancellation factor 4 derived in the module doc; terms already relative
// to log1p(z) on the rⱼ = 1 branch carry over as log.rs derives them,
// since the product by log₁₀e preserves relative error.

/// The series truncation, relative to log₁₀ x: log.rs's `LOG_FAST_POLY`
/// shape, the larger of (C/R)·(1 + 2⁻⁶) near 1 and 2⁸·C elsewhere, times
/// the cancellation factor 4 for the elsewhere branch (near 1 the factor
/// is 1, but the maximum keeps the derivation one line).
const L10_FAST_POLY: f64 = {
    let near1 = tl::LOG_FAST_POLY_BOUND / tl::LOG_Z_RADIUS * (1.0 + neg_pow2(6));
    let other = tl::LOG_FAST_POLY_BOUND * 256.0 * 4.0;
    if near1 > other { near1 } else { other }
};

/// The series' double tail: log.rs derives under 2⁻⁷³·² relative to log x
/// on its worst branch; the factor 4 gives 2⁻⁷¹·².
const L10_FAST_TAIL: f64 = neg_pow2(71);

/// The series' term z⁴·tail, formed in doubles: log.rs's `LOG_FAST_Z4`
/// derives under 2⁻⁷²·⁹⁴ relative to log x on its worst branch; the factor
/// 4 gives 2⁻⁷⁰·⁹⁴.
const L10_FAST_Z4: f64 = neg_pow2(70);

/// The double-double operations: the series' own (under 15u², log.rs), the
/// sum s = (−log rⱼ) + series (4u² of operands at most 3|s|), the product
/// log₁₀e·s (7u² of the result), and the outer addition (4u² of operands
/// at most 5·|log₁₀ x|, by the module doc's factor): under 60u², times the
/// factor 4 for the terms stated against s: under 2⁻⁹⁴.
const L10_FAST_DD: f64 = neg_pow2(94);

/// The table entry −log rⱼ as a double-double: within 2⁻¹⁰⁷·⁵ absolute
/// (log.rs), against |log₁₀ x| ≥ 2⁻⁸·log₁₀e on the branch where it is
/// nonzero: under 2⁻⁹⁷·³, times 4: bounded by 2⁻⁹⁵.
const L10_FAST_TABLE: f64 = neg_pow2(95);

/// The constants. log₁₀e as `LOG10E_HI` + `LOG10E_LO` is within 2⁻¹⁰⁶
/// relative, acting on the whole product: under 2⁻¹⁰⁶·4. e·`L10_HI` is
/// exact (42 significant bits times |e| < 2¹¹); e·`L10_LO` rounds by at
/// most 2⁻⁵³ of itself (|`L10_LO`| < 2⁻⁴³), and the split's tail is below
/// 2⁻⁹⁷, times |e|: against |log₁₀ x| ≥ |e|·ln 2·log₁₀e/2 > |e|·2⁻²·⁸,
/// under 2⁻⁹³·². In all, bounded by 2⁻⁹².
const L10_FAST_CONSTANTS: f64 = neg_pow2(92);

/// The fast path's relative error: the sum of its terms.
const L10_FAST_TOTAL: f64 =
    L10_FAST_POLY + L10_FAST_TAIL + L10_FAST_Z4 + L10_FAST_DD + L10_FAST_TABLE + L10_FAST_CONSTANTS;

/// The fast path's stated relative bound, the ε the rounding test uses.
const L10_FAST_REL: f64 = neg_pow2(63);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const L10_FAST_BUDGET_HOLDS: () = assert!(L10_FAST_TOTAL * SUM_SLACK <= L10_FAST_REL);

/// The target suffices for the data: Table 12.12's largest run is 68,
/// needing the value within 2^−(54 + 68 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const L10_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 68 + 1));

/// The 192-bit series and z: log.rs's `LOG_ACC_Z` and `LOG_ACC_POLY`
/// shapes (z is exact for a double input; the degree-26 claim), times the
/// factor 4: under 2⁻¹⁷⁸.
const L10_ACC_SERIES: f64 = {
    let near1 = tl::LOG_ACCURATE_POLY_BOUND / tl::LOG_Z_RADIUS * (1.0 + neg_pow2(6));
    let other = tl::LOG_ACCURATE_POLY_BOUND * 256.0 * 4.0;
    if near1 > other { near1 } else { other }
};

/// Horner over 26 steps and the closing product by z: log.rs derives
/// under 2⁻¹⁸⁵·² relative to log x; times 4: bounded by 2⁻¹⁸³.
const L10_ACC_HORNER: f64 = neg_pow2(183);

/// The 192-bit table entry −log rⱼ, within 2⁻¹⁹³·⁵ absolute, against
/// |log₁₀ x| ≥ 2⁻⁸·log₁₀e where nonzero, times 4: under 2⁻¹⁸¹.
const L10_ACC_TABLE: f64 = neg_pow2(181);

/// The constants and sums. log₁₀2 at two words: the |e|·`L10_WIDE_HI`
/// product truncates by 2⁻¹⁹¹ of itself and the split is short by under
/// 2⁻³⁷⁰·|e|, against |log₁₀ x| ≥ |e|·2⁻²·⁸: under 2⁻¹⁸⁷. log₁₀e at 192
/// bits: 2⁻¹⁹² relative of the product, times 4. The three additions
/// (s, e·log₁₀2 + product): each truncates by 2⁻¹⁹¹ of its result, whose
/// magnitude is at most 5·|log₁₀ x| by the module doc's factor: under
/// 2⁻¹⁸⁷·⁵. Bounded in all by 2⁻¹⁸⁵.
const L10_ACC_CONSTANTS: f64 = neg_pow2(185);

/// The accurate path's relative error before its one rounding.
pub(in crate::transcendental) const L10_ACCURATE_TOTAL: f64 =
    L10_ACC_SERIES + L10_ACC_HORNER + L10_ACC_TABLE + L10_ACC_CONSTANTS;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const L10_ACCURATE_BUDGET_HOLDS: () = assert!(L10_ACCURATE_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The base-10 logarithm.
#[must_use]
pub const fn log10(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if abs == 0 {
        return f64::NEG_INFINITY; // log10(±0) = −∞
    }
    if bits >> 63 == 1 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // x < 0, −∞ included
    }
    if abs == 0x7FF0_0000_0000_0000 {
        return f64::INFINITY;
    }
    if bits == 0x3FF0_0000_0000_0000 {
        return 0.0; // log10(1) = +0
    }
    if let Some(v) = log10_exact(bits) {
        return v;
    }
    if let Some(r) = round_dd(log10_kernel_dd(x), L10_FAST_REL) {
        return r;
    }
    log10_kernel_wide(Wide::from_f64(x)).to_f64()
}

/// The exact interception: `Some(k)` for x = 10ᵏ, k in 1..=22, by a
/// lookup on the exponent and one bits comparison (the doubles are
/// `exp10`'s table, the one copy), else `None`. For speed only: k is a
/// double, not a breakpoint, so the general path would round to it. The
/// self-checks call this directly, so a skipped or shifted interception is
/// caught on its own.
#[inline]
const fn log10_exact(bits: u64) -> Option<f64> {
    let field = (bits >> 52) as i32 - 1023;
    if field >= 1 && field <= 73 {
        let k = t::EXP_TO_K[field as usize];
        if k > 0 && bits == te::TEN_POW[k as usize].to_bits() {
            return Some(k as f64);
        }
    }
    None
}

/// log₁₀ x for a positive finite double, as a double-double within
/// `L10_FAST_TOTAL` relative: e·`L10_HI` + e·`L10_LO` (an exact pair), plus
/// log₁₀e·s with s = −log rⱼ + log1p(z) from `log`'s kernel parts.
#[inline]
pub(in crate::transcendental) const fn log10_kernel_dd(x: f64) -> Dd {
    let (e, nlr, series) = log_parts_dd(x);
    let s = nlr.add(series);
    let ef = e as f64; // |e| ≤ 1077, exact
    // e·L10_HI is exact; from_sum keeps the pair exact.
    let el10 = Dd::from_sum(ef * t::L10_HI, ef * t::L10_LO);
    el10.add(
        Dd {
            hi: t::LOG10E_HI,
            lo: t::LOG10E_LO,
        }
        .mul(s),
    )
}

/// log₁₀ u for a positive 192-bit u, before rounding, within
/// `L10_ACCURATE_TOTAL` relative: the same combination in the 192-bit
/// number, with log₁₀2 at two words.
#[inline]
pub(in crate::transcendental) const fn log10_kernel_wide(u: Wide) -> Wide {
    let (e, nlr, series) = log_parts_wide(u);
    let s = nlr.add(series);
    let kabs = e.unsigned_abs() as u64;
    let hi = t::L10_WIDE_HI.mul_u64(kabs);
    let lo = t::L10_WIDE_LO.mul_u64(kabs);
    let el10 = if e < 0 { hi.add(lo).neg() } else { hi.add(lo) };
    el10.add(t::LOG10E_WIDE.mul(s))
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::super::log10_tables as t;
    use super::{L10_FAST_REL, log10, log10_exact, log10_kernel_dd, log10_kernel_wide};
    use crate::arith::wide::Wide;
    use crate::arith::ziv::round_dd;
    use crate::transcendental::exponential::exp10_tables as te;

    /// The accurate path alone against the generated 192-bit references
    /// (one subnormal input, so |e| = 1074 and the 2⁵⁴ scaling are
    /// exercised; MAX; a plain value; a near-1 value on the rⱼ = 1
    /// branch): within 2⁻¹⁷⁰ relative.
    #[test]
    fn log10_accurate_path_meets_the_references() {
        for (xb, want) in t::LOG10_REFERENCE {
            let got = log10_kernel_wide(Wide::from_f64(f64::from_bits(xb)));
            let d = got.sub(want);
            assert!(
                d.is_zero() || d.exp - want.exp <= -170,
                "log10_kernel_wide({xb:#018X}) is 2^{} relative from its reference",
                d.exp - want.exp
            );
        }
    }

    /// Every exact interception is taken, and its neighbors go through the
    /// general path: each 10^k returns exactly k, and one ulp to either
    /// side agrees with the accurate kernel's own rounding (for small k
    /// that rounding is k itself, since log₁₀ of the neighbor lies within
    /// 2⁻⁵³ of k; the point is that the value comes from the kernel, not
    /// the table).
    #[test]
    fn log10_exact_interceptions_are_taken() {
        for (k, p) in te::TEN_POW.iter().enumerate().skip(1) {
            #[allow(clippy::cast_precision_loss, reason = "k ≤ 22 converts exactly")]
            let want = k as f64;
            let taken = log10_exact(p.to_bits()).expect("intercepted");
            assert_eq!(taken.to_bits(), want.to_bits(), "log10_exact at {k}");
            assert_eq!(log10(*p).to_bits(), want.to_bits(), "log10(10^{k})");
            for nb in [p.to_bits() + 1, p.to_bits() - 1] {
                assert!(log10_exact(nb).is_none(), "the neighbor of 10^{k}");
                let x = f64::from_bits(nb);
                let kernel = log10_kernel_wide(Wide::from_f64(x)).to_f64();
                assert_eq!(
                    log10(x).to_bits(),
                    kernel.to_bits(),
                    "the neighbor of 10^{k} must come from the kernel"
                );
            }
        }
        assert_eq!(log10(1.0).to_bits(), 0.0_f64.to_bits(), "log10(1) = +0");
    }

    /// The fast path against the accurate path wherever it accepts, on a
    /// seeded sample over the whole domain, and the measured decline
    /// fraction stays small (a loose ceiling; the per-band fractions are
    /// recorded in the step's installation document).
    #[test]
    fn log10_fast_path_agrees_with_the_accurate_path() {
        let mut state = 0x5EED_0000_0000_0011_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        let mut declined = 0_u32;
        let total = 65_536_u32;
        for _ in 0..total {
            let field = 1 + next() % 2046;
            let x = f64::from_bits(field << 52 | (next() & 0x000F_FFFF_FFFF_FFFF));
            match round_dd(log10_kernel_dd(x), L10_FAST_REL) {
                Some(d) => {
                    assert_eq!(
                        d.to_bits(),
                        log10_kernel_wide(Wide::from_f64(x)).to_f64().to_bits(),
                        "fast and accurate disagree at {x:e}"
                    );
                }
                None => declined += 1,
            }
        }
        assert!(
            declined * 16 < total,
            "the fast path declined {declined} of {total}"
        );
    }
}
