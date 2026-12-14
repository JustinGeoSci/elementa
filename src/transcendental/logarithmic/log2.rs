// src/transcendental/logarithmic/log2.rs

//! The base-2 logarithm `log2(x) = log₂ x`, correctly rounded over the
//! whole domain.
//!
//! # Method (Ziv's two steps, on `log`'s kernel parts)
//!
//! `log`'s reduction gives x = 2ᵉ·m with s = −log rⱼ + log1p(z) and
//! log x = e·ln 2 + s ([`log_parts_dd`]; `log2` is IEEE 754-2019
//! Table 9.1, p. 59). Dividing by ln 2,
//!
//! ```text
//! log₂ x = e + s/ln 2.
//! ```
//!
//! e is an integer and carries no error at all; only s, at most
//! ln √2 ≈ 0.347 in magnitude, is multiplied by the inexact constant 1/ln 2.
//! So the result's leading part has no reduction error, and nothing in the
//! error budget scales with |e|.
//!
//! **No harmful cancellation.** For e ≠ 0, |s/ln 2| ≤ 1/2 and |e| ≥ 1, so
//! |log₂ x| ≥ 1/2, and the operands' magnitudes sum to at most
//! |e| + 1/2 ≤ 3·|log₂ x|: an absolute error against the operands is
//! relative to the result within a factor of 3, and the budgets use 4, as
//! `log10` does. An error relative to s is relative to the result within a
//! factor of 1, since |s/ln 2| ≤ |log₂ x| on every branch. For e = 0 and
//! rⱼ = 1, s is the series on the exact z = x − 1 with full relative
//! precision, and the product by 1/ln 2 keeps it. For e = 0 and rⱼ ≠ 1,
//! |s| = |log m| ≥ 2⁻⁸ (as in log.rs) and log₂ x = s/ln 2.
//!
//! # Correct rounding
//!
//! The fast path's bound is rigorous and its test is exact, so an accepted
//! result is correctly rounded. The accurate path is within 2⁻¹⁶⁷ relative
//! of log₂ x. No log₂ x has more than 55 identical bits after the rounding
//! bit, so the true value is more than 2^−(54 + 55 + 1) relative from every
//! breakpoint and the single rounding is correct:
//!
//! - **x ≥ 2⁻¹⁰²⁴:** Lefèvre and Muller, "Worst Cases for Correct Rounding
//!   of the Elementary Functions in Double Precision" (2003), Property 4
//!   (p. 16), §5.2 (pp. 15–16) and Table 7 (p. 18): at most 55 identical
//!   bits. The mirror of §5.2 maps x = m·2⁻ᵖ onto m·2^(p−1), so the inputs
//!   from 2⁻¹⁰²⁴ to 2⁻¹⁰²² are covered through normal inputs (Table 7's
//!   caption names the exponents down to −1024).
//! - **2⁻¹⁰⁷⁴ ≤ x < 2⁻¹⁰²⁴:** a complete search of that range, concluded
//!   2026-11-30, listing every subnormal input whose log₂ lies within 2⁻⁴⁴
//!   ulp of a double or a midpoint; the deepest listed case has 51
//!   identical bits, and every unlisted input at most 43.
//!
//! There are no other gaps. Results are never subnormal: the smallest
//! nonzero |log₂ x| is about 2⁻⁵³/ln 2, at the doubles next to 1. The only
//! exact cases are the powers of two, log₂ 2ᵉ = e, subnormal powers
//! included: a double is x = a·2ᵉ with a odd, and log₂ x = p/q would give
//! aᵠ·2^(eq) = 2ᵖ, so a = 1 by unique factorization, and every other log₂ x
//! is irrational. They are intercepted below for speed and clarity, not
//! correctness: e is a double, not a breakpoint.
//!
//! # Special values
//!
//! `log2(NaN)` and `log2(x)` for x < 0, −∞ included, are the canonical
//! NaN; `log2(±0) = −∞`; `log2(+∞) = +∞`; `log2(1) = +0` (N3220
//! F.10.3.15, p. 528).

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::cast_possible_wrap,
    reason = "every cast is the reduction's integer bookkeeping: e is in \
              −1074..=1023 and the exponent field is in 0..2048; each bound \
              is in the rustdoc"
)]

use super::log::{log_parts_dd, log_parts_wide};
use super::log_tables as tl;
use super::log2_tables as t;
use crate::arith::dd::Dd;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms, every one a rigorous bound derived
// in its doc comment, as in log.rs and log10.rs. The polynomial terms are
// log's machine-checked claims, reused unchanged: the parts come from log's
// own kernel on the same intervals. Errors relative to s map to the result
// one to one; errors absolute against the operands are converted by the
// cancellation factor 4 derived in the module doc. Every term is stated as
// log10.rs states its counterpart, which over-covers this simpler sum (e is
// exact here; log10 carries the split of log₁₀2 times |e|).

/// The series truncation, relative to log₂ x: log.rs's `LOG_FAST_POLY`
/// shape, the larger of (C/R)·(1 + 2⁻⁶) near 1 and 2⁸·C elsewhere, times
/// the cancellation factor 4 for the elsewhere branch.
const L2_FAST_POLY: f64 = {
    let near1 = tl::LOG_FAST_POLY_BOUND / tl::LOG_Z_RADIUS * (1.0 + neg_pow2(6));
    let other = tl::LOG_FAST_POLY_BOUND * 256.0 * 4.0;
    if near1 > other { near1 } else { other }
};

/// The series' double tail: log.rs derives under 2⁻⁷³·² relative to log x
/// on its worst branch; the factor 4 gives 2⁻⁷¹·².
const L2_FAST_TAIL: f64 = neg_pow2(71);

/// The series' term z⁴·tail, formed in doubles: log.rs's `LOG_FAST_Z4`
/// derives under 2⁻⁷²·⁹⁴ relative to log x on its worst branch; the factor
/// 4 gives 2⁻⁷⁰·⁹⁴.
const L2_FAST_Z4: f64 = neg_pow2(70);

/// The double-double operations: the series' own (under 15u², log.rs), the
/// sum s = (−log rⱼ) + series (4u² of operands at most 3|s|), the product
/// (1/ln 2)·s (7u² of the result), and the outer addition e + product (4u²
/// of operands at most 3·|log₂ x|): under 60u², times the factor 4: under
/// 2⁻⁹⁴.
const L2_FAST_DD: f64 = neg_pow2(94);

/// The table entry −log rⱼ as a double-double: within 2⁻¹⁰⁷·⁵ absolute
/// (log.rs), against |log₂ x| ≥ 2⁻⁸/ln 2 on the branch where it is
/// nonzero, times 4: bounded by 2⁻⁹⁵.
const L2_FAST_TABLE: f64 = neg_pow2(95);

/// The constant: 1/ln 2 as `INVLN2_HI` + `INVLN2_LO` is within 2⁻¹⁰⁶
/// relative, acting on the product, whose magnitude is at most |log₂ x|:
/// under 2⁻¹⁰⁶, bounded by 2⁻¹⁰⁰. e is exact, so nothing scales with |e|.
const L2_FAST_CONSTANTS: f64 = neg_pow2(100);

/// The fast path's relative error: the sum of its terms.
const L2_FAST_TOTAL: f64 =
    L2_FAST_POLY + L2_FAST_TAIL + L2_FAST_Z4 + L2_FAST_DD + L2_FAST_TABLE + L2_FAST_CONSTANTS;

/// The fast path's stated relative bound, the ε the rounding test uses.
const L2_FAST_REL: f64 = neg_pow2(63);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const L2_FAST_BUDGET_HOLDS: () = assert!(L2_FAST_TOTAL * SUM_SLACK <= L2_FAST_REL);

/// The target suffices for the data: the largest run is 55 (LM2003
/// Property 4), needing the value within 2^−(54 + 55 + 1); the subnormal
/// range's 51 asks for less.
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const L2_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 55 + 1));

/// The 192-bit series and z: log.rs's `LOG_ACC_Z` and `LOG_ACC_POLY`
/// shapes (z is exact for a double input; the degree-26 claim), times the
/// factor 4: under 2⁻¹⁷⁸.
const L2_ACC_SERIES: f64 = {
    let near1 = tl::LOG_ACCURATE_POLY_BOUND / tl::LOG_Z_RADIUS * (1.0 + neg_pow2(6));
    let other = tl::LOG_ACCURATE_POLY_BOUND * 256.0 * 4.0;
    if near1 > other { near1 } else { other }
};

/// Horner over 26 steps and the closing product by z: log.rs derives
/// under 2⁻¹⁸⁵·² relative to log x; times 4: bounded by 2⁻¹⁸³.
const L2_ACC_HORNER: f64 = neg_pow2(183);

/// The 192-bit table entry −log rⱼ, within 2⁻¹⁹³·⁵ absolute, against
/// |log₂ x| ≥ 2⁻⁸/ln 2 where nonzero, times 4: under 2⁻¹⁸¹.
const L2_ACC_TABLE: f64 = neg_pow2(181);

/// The constant and the sums: 1/ln 2 at 192 bits is 2⁻¹⁹² relative of the
/// product; the product truncates by 2⁻¹⁹¹ of itself; the two additions
/// (s, and e + product) each truncate by 2⁻¹⁹¹ of results at most
/// 3·|log₂ x|: under 2⁻¹⁸⁸ in all, bounded by 2⁻¹⁸⁵. e converts exactly.
const L2_ACC_CONSTANTS: f64 = neg_pow2(185);

/// The accurate path's relative error before its one rounding.
pub(in crate::transcendental) const L2_ACCURATE_TOTAL: f64 =
    L2_ACC_SERIES + L2_ACC_HORNER + L2_ACC_TABLE + L2_ACC_CONSTANTS;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const L2_ACCURATE_BUDGET_HOLDS: () = assert!(L2_ACCURATE_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The base-2 logarithm.
#[must_use]
pub const fn log2(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if abs == 0 {
        return f64::NEG_INFINITY; // log2(±0) = −∞
    }
    if bits >> 63 == 1 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // x < 0, −∞ included
    }
    if abs == 0x7FF0_0000_0000_0000 {
        return f64::INFINITY;
    }
    if bits == 0x3FF0_0000_0000_0000 {
        return 0.0; // log2(1) = +0
    }
    if let Some(v) = log2_exact(bits) {
        return v;
    }
    if let Some(r) = round_dd(log2_kernel_dd(x), L2_FAST_REL) {
        return r;
    }
    log2_kernel_wide(Wide::from_f64(x)).to_f64()
}

/// The exact interception: `Some(e)` for x = 2ᵉ (a normal power has a zero
/// significand field; a subnormal power has a single bit set), else
/// `None`. For speed and clarity only: e is a double, not a breakpoint,
/// so the general path would round to it. The self-checks call this
/// directly.
#[inline]
const fn log2_exact(bits: u64) -> Option<f64> {
    let field = (bits >> 52) as i32;
    let frac = bits & 0x000F_FFFF_FFFF_FFFF;
    if field != 0 {
        if frac == 0 {
            return Some((field - 1023) as f64);
        }
        return None;
    }
    if frac.is_power_of_two() {
        // A subnormal power 2^(i − 1074), i the bit's position.
        return Some(frac.trailing_zeros() as f64 - 1074.0);
    }
    None
}

/// log₂ x for a positive finite double that is not a power of two, as a
/// double-double within `L2_FAST_TOTAL` relative: e + (1/ln 2)·s with
/// s = −log rⱼ + log1p(z) from `log`'s kernel parts.
#[inline]
pub(in crate::transcendental) const fn log2_kernel_dd(x: f64) -> Dd {
    let (e, nlr, series) = log_parts_dd(x);
    let s = nlr.add(series);
    let prod = Dd {
        hi: t::INVLN2_HI,
        lo: t::INVLN2_LO,
    }
    .mul(s);
    prod.add_f64(e as f64) // |e| ≤ 1074, exact
}

/// log₂ u for a positive 192-bit u, before rounding, within
/// `L2_ACCURATE_TOTAL` relative: the same combination in the 192-bit
/// number.
#[inline]
pub(in crate::transcendental) const fn log2_kernel_wide(u: Wide) -> Wide {
    let (e, nlr, series) = log_parts_wide(u);
    let s = nlr.add(series);
    Wide::from_f64(e as f64).add(t::INVLN2_WIDE.mul(s))
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::super::log2_tables as t;
    use super::{L2_FAST_REL, log2, log2_exact, log2_kernel_dd, log2_kernel_wide};
    use crate::arith::wide::Wide;
    use crate::arith::ziv::round_dd;

    /// The accurate path alone against the generated 192-bit references (a
    /// subnormal input, MAX, a plain value, a near-1 value on the rⱼ = 1
    /// branch): within 2⁻¹⁷⁰ relative.
    #[test]
    fn log2_accurate_path_meets_the_references() {
        for (xb, want) in t::LOG2_REFERENCE {
            let got = log2_kernel_wide(Wide::from_f64(f64::from_bits(xb)));
            let d = got.sub(want);
            assert!(
                d.is_zero() || d.exp - want.exp <= -170,
                "log2_kernel_wide({xb:#018X}) is 2^{} relative from its reference",
                d.exp - want.exp
            );
        }
    }

    /// Every power of two, subnormal powers included, is intercepted with
    /// its exponent, and its neighbors go through the general path, their
    /// value coming from the kernel.
    #[test]
    fn log2_exact_interceptions_are_taken() {
        for e in -1074_i32..=1023 {
            let p = if e >= -1022 {
                f64::from_bits(((e + 1023) as u64) << 52)
            } else {
                f64::from_bits(1_u64 << (e + 1074))
            };
            let want = f64::from(e);
            let taken = log2_exact(p.to_bits()).expect("intercepted");
            assert_eq!(taken.to_bits(), want.to_bits(), "log2_exact(2^{e})");
            if e != 0 {
                assert_eq!(log2(p).to_bits(), want.to_bits(), "log2(2^{e})");
            }
            for nb in [p.to_bits() + 1, p.to_bits() - 1] {
                if nb == 0 || nb >= 0x7FF0_0000_0000_0000 {
                    continue;
                }
                let x = f64::from_bits(nb);
                if nb.is_power_of_two() && nb < 1 << 52 {
                    continue; // a subnormal power's neighbor that is itself a power
                }
                assert!(log2_exact(nb).is_none(), "the neighbor of 2^{e}");
                let kernel = log2_kernel_wide(Wide::from_f64(x)).to_f64();
                assert_eq!(
                    log2(x).to_bits(),
                    kernel.to_bits(),
                    "the neighbor of 2^{e} must come from the kernel"
                );
            }
        }
        assert_eq!(log2(1.0).to_bits(), 0.0_f64.to_bits(), "log2(1) = +0");
    }

    /// The fast path against the accurate path wherever it accepts, on a
    /// seeded sample over the whole domain (subnormals included), and the
    /// measured decline fraction stays small.
    #[test]
    fn log2_fast_path_agrees_with_the_accurate_path() {
        let mut state = 0x5EED_0000_0000_0022_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        let mut declined = 0_u32;
        let total = 65_536_u32;
        for _ in 0..total {
            let field = next() % 2047;
            let x = f64::from_bits(field << 52 | (next() & 0x000F_FFFF_FFFF_FFFF));
            if x == 0.0 || log2_exact(x.to_bits()).is_some() {
                continue;
            }
            match round_dd(log2_kernel_dd(x), L2_FAST_REL) {
                Some(d) => {
                    assert_eq!(
                        d.to_bits(),
                        log2_kernel_wide(Wide::from_f64(x)).to_f64().to_bits(),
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
