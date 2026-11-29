// src/transcendental/hyperbolic/cosh.rs

//! The hyperbolic cosine `cosh(x) = (eˣ + e⁻ˣ)/2`, correctly rounded over
//! the whole domain, from the exponential pair `sinh.rs` describes.
//!
//! # Method (Ziv's two steps)
//!
//! cosh is even, so a = |x|. **Fast path:** one branch for the whole range,
//! the mantissas A = 2^(j/128)·eʳ and B = 2^(j′/128)·e^(−r) from one
//! reduction, A + 2^(m′−m)·B in double-double, times 2^(m−1); from `X_DROP`
//! up, B is omitted. Both terms are positive, so nothing cancels. Near 0,
//! k = 0, r = a exactly, and the mantissa is eᵃ + e⁻ᵃ ≥ 2, so no separate
//! small-argument series is needed for relative precision. ε = 2⁻⁶³.
//! **Accurate path:** e^a and e^−a from `exp`'s 192-bit kernel, their sum
//! halved, within 2⁻¹⁶⁷, rounded once. The definition is IEEE 754-2019
//! Table 9.1 (continued), p. 60.
//!
//! # Correct rounding
//!
//! An accepted fast result is correctly rounded. CORE-MATH's `cosh.wc` (commit
//! `fd1314b1`, lines 2066–2070) lists every input with at least 43 identical
//! bits after the rounding bit for 2⁻²⁶ ≤ |x| < 0x1.633ce8fb9f88p+9, from a
//! `BaCSeL` search; the largest run there is 89, which needs 2^−(54 + 89 + 1),
//! inside the accurate path's 2⁻¹⁶⁷. The rest:
//!
//! - **|x| < `X_TINY_C` rounds to 1.** For 0 < a < 2⁻²⁰,
//!   1 < cosh a < 1 + a²/2 + a⁴/20. The double above 1 is 1 + 2⁻⁵², so cosh a
//!   rounds to 1 while a²/2 + a⁴/20 < 2⁻⁵³, which holds for a < 2⁻²⁶ (there
//!   a²/2 < 2⁻⁵³ and the quartic term is below 2⁻¹⁰⁶). cosh a is irrational
//!   at every nonzero double, so there is no tie. `X_TINY_C` is the
//!   generator's first double that doesn't round to 1: exactly 2⁻²⁶, in
//!   agreement with Lefèvre and Muller (2003, p. 10) and `cosh.wc`'s note.
//! - **Overflow.** Above `X_OVF_H` (the same double as for `sinh`; the
//!   generator refines it for each function and they agree), +∞.
//!
//! The bounds are sums of named terms below, checked at compile time; the
//! only polynomial terms are `exp`'s, inside its exported totals.
//!
//! # Special values
//!
//! `cosh(NaN)` is the canonical NaN; `cosh(±0) = 1`; `cosh(±∞) = +∞`; above
//! `X_OVF_H` in magnitude, +∞; for |x| < `X_TINY_C`, exactly 1.

use super::hyperbolic_tables as t;
use super::sinh::{HYP_FAST_REL, PAIR_DROP, PAIR_MANT_TOTAL, exp_pair_dd, scale_half};
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{
    ACCURATE_TARGET, EXP_ACCURATE_TOTAL, SUM_SLACK, exp_wide, neg_pow2,
};

// ===========================================================================
// Error budgets
// ===========================================================================

/// The fast sum: each mantissa carries at most `PAIR_MANT_TOTAL` relative,
/// and with both terms positive the sum carries at most the larger; the
/// double-double addition errs by at most 4u²·(A + B′), relative to that
/// same sum. Above `X_DROP` the omitted term adds `PAIR_DROP` (as for
/// `sinh`, with no cancellation). Scaling by 2^(m−1) is exact.
const COSH_FAST_TOTAL: f64 = PAIR_MANT_TOTAL + neg_pow2(104) + PAIR_DROP;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const COSH_FAST_BUDGET_HOLDS: () = assert!(COSH_FAST_TOTAL * SUM_SLACK <= HYP_FAST_REL);

/// The accurate sum: each exponential within `EXP_ACCURATE_TOTAL` relative
/// (see `sinh`'s note on its reduction term), the sum of two positive terms
/// carries at most that, the addition truncates by at most 2⁻¹⁹¹, and halving
/// is exact.
const COSH_ACC_TOTAL: f64 = EXP_ACCURATE_TOTAL + neg_pow2(191);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const COSH_ACC_BUDGET_HOLDS: () = assert!(COSH_ACC_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for `cosh`: its largest run on the completeness
/// domain is 89, which needs 2^−(54 + 89 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const COSH_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 89 + 1));

// ===========================================================================
// The function
// ===========================================================================

/// The hyperbolic cosine.
#[must_use]
pub const fn cosh(x: f64) -> f64 {
    let abs = x.to_bits() & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if abs < t::X_TINY_C.to_bits() {
        return 1.0; // |x| < X_TINY_C: cosh x rounds to 1 (includes ±0)
    }
    let a = f64::from_bits(abs);
    if a > t::X_OVF_H {
        return f64::INFINITY; // ±∞ and every |x| past the overflow boundary
    }
    let (mant, m) = exp_pair_dd(a, false);
    if let Some(d) = round_dd(mant, HYP_FAST_REL) {
        return scale_half(d, m);
    }
    cosh_wide(a).to_f64()
}

/// cosh a for a = |x| in the 192-bit number, before the final rounding,
/// within 2⁻¹⁶⁷ relative.
#[inline]
pub(in crate::transcendental) const fn cosh_wide(a: f64) -> Wide {
    let mut s = exp_wide(a).add(exp_wide(-a));
    s.exp -= 1; // halving is exact
    s
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::cosh_wide;
    use crate::arith::ziv::round_dd;
    use crate::transcendental::hyperbolic::hyperbolic_tables as t;
    use crate::transcendental::hyperbolic::sinh::{HYP_FAST_REL, exp_pair_dd};

    /// The published worst cases (Lefèvre–Muller 2003, Table 14, p. 22) and
    /// the hardest case of `cosh.wc`, and `X_OVF_H`, evaluated **through the
    /// accurate path alone**.
    #[test]
    fn cosh_accurate_path_alone_decides_the_worst_cases() {
        for &(x, want) in &COSH_HARD {
            let got = cosh_wide(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "accurate cosh at {x:#018X}");
        }
    }

    /// How often the fast path declines on a seeded sample, half log-uniform
    /// over the whole finite range, half uniform on (0, 40); a loose ceiling,
    /// as for `sinh`.
    #[test]
    fn cosh_fast_path_fraction_stays_small() {
        let mut state = 0x5EED_0000_0000_0005_u64;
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
                f64::from_bits((970 + next() % 63) << 52 | (next() & 0x000F_FFFF_FFFF_FFFF))
            } else {
                #[allow(
                    clippy::cast_precision_loss,
                    reason = "53 explicit bits survive the shift"
                )]
                let u = (next() >> 11) as f64 * f64::from_bits((1023_u64 - 53) << 52);
                40.0 * u
            };
            if !(t::X_TINY_C..=t::X_OVF_H).contains(&a) {
                continue;
            }
            total += 1;
            if round_dd(exp_pair_dd(a, false).0, HYP_FAST_REL).is_none() {
                declined += 1;
            }
        }
        assert!(
            declined * 16 < total,
            "the fast path declined {declined} of {total}"
        );
    }

    /// The hard cases the accurate-path self-check runs: (input, cosh).
    static COSH_HARD: [(u64, u64); 8] = [
        (0x3F91_7D8A_9F20_6217, 0x3FF0_0098_F5F0_9BE4), // run 54
        (0x3FCB_F030_5E2C_6C37, 0x3FF0_61F4_C39E_16F2), // run 54
        (0x3FE0_3923_F2B4_7C07, 0x3FF2_19C1_989E_3373), // run 54
        (0x3FEA_6031_CD5F_93BA, 0x3FF5_BFF0_41B2_60FE), // run 54
        (0x3FF1_04B6_48F1_13A1, 0x3FF9_EFDC_A62B_700A), // run 55
        (0x400E_A5F2_F2E4_B0C5, 0x4037_10DB_0CD0_FED6), // run 57
        (0x3E87_FFFF_FFFF_FFF7, 0x3FF0_0000_0000_0048), // run 89, the hardest case of cosh.wc
        (0x4086_33CE_8FB9_F87D, 0x7FEF_FFFF_FFFF_FD3B), // X_OVF_H
    ];
}
