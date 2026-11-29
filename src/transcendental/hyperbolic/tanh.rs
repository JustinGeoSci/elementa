// src/transcendental/hyperbolic/tanh.rs

//! The hyperbolic tangent `tanh(x) = sinh x / cosh x`, correctly rounded
//! over the whole domain, computed as E/(E + 2) with E = eˣ·eˣ − 1 from
//! `expm1`'s kernels.
//!
//! # Method (Ziv's two steps)
//!
//! tanh is odd, so a = |x|, and tanh a = (e²ᵃ − 1)/(e²ᵃ + 1) = E/(E + 2)
//! with E = expm1(2a), an algebraic form of the definition (IEEE 754-2019
//! Table 9.1 (continued), p. 60). Doubling a is exact: a < `X_SAT` < 2⁵ on
//! both paths, far from overflow. The quotient has no cancellation
//! anywhere (E > 0, so E + 2 > 2), and E's relative error reaches the
//! quotient damped by the factor 2/(E + 2) ≤ 1, because numerator and
//! denominator carry the same E. Near 0 the form inherits `expm1`'s own
//! small branch, which keeps relative precision, so tanh needs no small
//! branch of its own, and no polynomial, table, or bound input of its own.
//!
//! **Fast path.** E as a double-double from `expm1`'s fast kernel at 2a
//! (within `EXPM1_FAST_TOTAL` relative), D = E + 2 by the double-double
//! add-a-double, Q = E/D by the double-double division, then Ziv's test
//! with ε = 2⁻⁶². **Accurate path.** E from `expm1`'s 192-bit kernel
//! (within `EXPM1_WIDE_TOTAL` relative), D = E + 2 and Q = E·(1/D) in the
//! 192-bit number, within 2⁻¹⁶⁷, rounded once.
//!
//! # Correct rounding
//!
//! An accepted fast result is correctly rounded: the bound is rigorous and the
//! test exact. The accurate path is within 2⁻¹⁶⁷ relative. CORE-MATH's
//! `tanh.wc` (commit `fd1314b1`, lines 1876–1878) lists every input with at
//! least 43 identical bits after the rounding bit for 0x1.d12ed0af1a27fp−27 ≤
//! x < 0x1.30fc1931f09cap+4, from a finished `BaCSeL` search (`-m 44`); the
//! largest run there is 78, which needs 2^−(54 + 78 + 1), inside the target.
//! Lefèvre and Muller 2003 has no `tanh` table, so the file is the single
//! source. The rest:
//!
//! - **|x| < `X_TINY_T` rounds to x.** For 0 < x < 2⁻²⁰ the alternating
//!   series puts x − tanh x strictly between x³/3 − 2x⁵/15 and x³/3, so the
//!   result lies **below** x and the gap that binds is the one to the next
//!   double down. Off a binade's lower edge that gap is ulp(x), and in the
//!   binade [2⁻²⁷, 2⁻²⁶) the demand x³/3 < ulp/2 = 2⁻⁸⁰ holds up to
//!   ∛3·2^(−80/3) ≈ 0x1.d12ed0af1a28p−27, with room to spare in every lower
//!   binade (x³ shrinks eight times as fast as the ulp). At x = 2⁻ᵏ itself
//!   the next double down is only ulp/4 away, so the demand sharpens to
//!   x³/3 < 2⁻ᵏ⁻⁵⁴, which holds for every k ≥ 27 (at k = 27:
//!   2⁻⁸¹/3 < 2⁻⁸¹); the powers of two from 2⁻²⁷ down to the smallest
//!   subnormal are each checked by the oracle, because they are the inputs
//!   where the halved gap matters. Subnormal x: x³/3 < 2⁻¹⁰⁷⁵·x, far below
//!   half an ulp. No tie is possible: tanh x is irrational at every nonzero
//!   double. `X_TINY_T` is the generator's exact first double that does not
//!   round to itself, one double above `tanh.wc`'s range start (the range's
//!   first input itself still rounds to x, as the reference evaluation
//!   confirms), and
//!   the seam tests check the 32 doubles on each side. Negative x follows
//!   by oddness.
//! - **|x| ≥ `X_SAT` gives ±1.** 1 − tanh x = 2/(e²ˣ + 1) < 2e⁻²ˣ is
//!   decreasing, and the midpoint between 1 − 2⁻⁵³ and 1 is 1 − 2⁻⁵⁴, never
//!   attained (no tie, as above). So tanh x rounds to 1 exactly from the
//!   first double where 2/(e²ˣ + 1) < 2⁻⁵⁴, near 27.5·ln 2 ≈ 19.06.
//!   `X_SAT` is that double, refined against the predicate itself; it
//!   agrees with `tanh.wc`'s own statement of the smallest input rounding
//!   to 1, and it is exactly half of the hyperbolic table's `X_DROP`
//!   (both generators check their side).
//!
//! The bounds are sums of named terms below, checked at compile time; the
//! only polynomial terms are `expm1`'s, inside its exported totals.
//!
//! # Special values
//!
//! `tanh(NaN)` is the canonical NaN; `tanh(±0) = ±0`; `tanh(±∞) = ±1`;
//! at and above `X_SAT` in magnitude, ±1; for |x| < `X_TINY_T`, exactly x.

use super::tanh_tables as t;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};
use crate::transcendental::exponential::expm1::{
    EXPM1_FAST_TOTAL, EXPM1_WIDE_TOTAL, expm1_fast_dd, expm1_wide,
};

// ===========================================================================
// Error budgets
// ===========================================================================

/// The fast path's stated relative bound, the ε the rounding test uses:
/// 2⁻⁶², the same figure `expm1` itself proves, since the quotient adds
/// only the 2⁻¹⁰⁰-level terms below (the budget assert checks the sum).
const TANH_FAST_REL: f64 = neg_pow2(62);

/// E's error through the quotient. The computed Ê = E·(1 + e) with
/// |e| ≤ `EXPM1_FAST_TOTAL` feeds both the numerator and the denominator,
/// so the exact quotient Ê/(Ê + 2) differs from E/(E + 2) relatively by at
/// most |e|·2/(E + 2)·(1 + O(e)) ≤ |e|·(1 + O(e)): the sensitivity
/// E·(d/dE)·ln(E/(E + 2)) = 2/(E + 2) is below 1 for every E > 0. The
/// O(e) factors are far inside the budget's slack.
const FAST_E: f64 = EXPM1_FAST_TOTAL;

/// The addition D = E + 2: `add_f64` errs by at most 2u²·(E + 2) absolute
/// (no cancellation, both terms positive), so at most 2u²·(1 + O(u))
/// relative to D, and a relative error of the denominator reaches the
/// quotient with factor 1. Bounded by 2⁻¹⁰⁰.
const FAST_ADD: f64 = neg_pow2(100);

/// The double-double division's derived bound, 16u² (`Dd::div`; its
/// precondition holds: E is in (2⁻²⁷, 2⁵⁶), so E, D = E + 2, and the
/// quotient's intermediates all sit between 2⁻³⁰ and 2⁵⁷). Bounded by
/// 2⁻¹⁰¹.
const FAST_DIV: f64 = neg_pow2(101);

/// The fast path's total relative error.
const FAST_TOTAL: f64 = FAST_E + FAST_ADD + FAST_DIV;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const FAST_BUDGET_HOLDS: () = assert!(FAST_TOTAL * SUM_SLACK <= TANH_FAST_REL);

/// The accurate E, through the quotient with the same factor 2/(E + 2) ≤ 1.
const ACC_E: f64 = EXPM1_WIDE_TOTAL;

/// The accurate addition D = E + 2: both terms positive, so the truncation
/// is at most 2⁻¹⁹¹ of D, reaching the quotient with factor 1. Bounded by
/// 2⁻¹⁹⁰.
const ACC_ADD: f64 = neg_pow2(190);

/// The 192-bit division's derived bound (`Wide::div`; its precondition
/// holds: D is in [2, 2⁵⁷)).
const ACC_DIV: f64 = neg_pow2(187);

/// The accurate path's total relative error before the one rounding.
const ACC_TOTAL: f64 = ACC_E + ACC_ADD + ACC_DIV;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ACC_BUDGET_HOLDS: () = assert!(ACC_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for `tanh`: its largest run on the completeness
/// domain is 78, which needs 2^−(54 + 78 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const TANH_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 78 + 1));

// ===========================================================================
// The function
// ===========================================================================

/// The hyperbolic tangent.
#[must_use]
pub const fn tanh(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if abs < t::X_TINY_T.to_bits() {
        return x; // |x| < X_TINY_T: tanh x rounds to x (keeps ±0, subnormals)
    }
    let a = f64::from_bits(abs);
    let r = if a >= t::X_SAT {
        1.0 // saturation, ±∞ included
    } else if let Some(r) = tanh_fast(a) {
        r
    } else {
        tanh_wide(a).to_f64()
    };
    if bits >> 63 == 1 { -r } else { r } // odd: negation is exact
}

/// The fast path for a = |x| in [`X_TINY_T`, `X_SAT`): E/(E + 2) in
/// double-double. 2a is exact (a < 2⁵), and E is never `None` here
/// (`expm1_fast_dd` declines only above about 709), but a decline would
/// fall through to the accurate path, which is total.
#[inline]
const fn tanh_fast(a: f64) -> Option<f64> {
    let Some(e) = expm1_fast_dd(2.0 * a) else {
        return None;
    };
    let d = e.add_f64(2.0);
    round_dd(e.div(d), TANH_FAST_REL)
}

/// tanh a for a = |x| in [`X_TINY_T`, `X_SAT`) in the 192-bit number,
/// before the final rounding, within 2⁻¹⁶⁷ relative. The result is in
/// (2⁻²⁸, 1), always normal.
#[inline]
const fn tanh_wide(a: f64) -> Wide {
    let e = expm1_wide(2.0 * a);
    let d = e.add(Wide::from_f64(2.0));
    e.div(d)
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{tanh_fast, tanh_wide};
    use crate::arith::wide::Wide;
    use crate::transcendental::hyperbolic::tanh_tables as t;

    /// 2^k as a double, for |k| ≤ 1022.
    fn pow2(k: i32) -> f64 {
        f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
    }

    /// The deepest cases of the CORE-MATH data (the run-78 maximum down
    /// through run 56), the file's stated largest input not rounding to 1,
    /// and the first input of each path branch, evaluated **through the
    /// accurate path alone**, so the 192-bit path is exercised even where
    /// the fast path would have answered.
    #[test]
    fn tanh_accurate_path_alone_decides_the_worst_cases() {
        for &(x, want) in &TANH_HARD {
            let got = tanh_wide(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "accurate tanh at {x:#018X}");
        }
    }

    /// The accurate kernel against tanh 2a = 2t/(1 + t²), formed from the
    /// same kernel and the 192-bit operations, to 2⁻¹⁷⁸ relative. The large
    /// inputs are chosen so `expm1`'s reductions at 2a and 4a use
    /// k₂ = 2k₁ ± 1 (checked here), where a short reduction constant's
    /// error does not cancel between the sides; the inputs below 2⁻⁶ put 2a
    /// on the direct-series branch and 4a on the subtraction branch (or
    /// both on the series), so a shortened series or a lost Newton step
    /// shows; 0.3 and 1.375 sit both sides on the subtraction branch.
    #[test]
    fn tanh_accurate_kernel_meets_the_doubling_identity() {
        let step = core::f64::consts::LN_2 / 128.0;
        let mut inputs = [0.0_f64; 7];
        for (slot, k) in inputs.iter_mut().zip([1_730_i64, 600, 92]) {
            #[allow(clippy::cast_precision_loss, reason = "k < 2^11")]
            let a = (k as f64 + 0.4) * step / 2.0;
            let k1 = crate::transcendental::exponential::exp::reduce_k(2.0 * a);
            let k2 = crate::transcendental::exponential::exp::reduce_k(4.0 * a);
            assert!(
                k2 == 2 * k1 + 1 || k2 == 2 * k1 - 1,
                "k₂ = 2k₁ ± 1 at {a:e}"
            );
            *slot = a;
        }
        inputs[3] = 0.3;
        inputs[4] = 1.375;
        inputs[5] = 0.013; // 2a on the series branch, 4a past it
        inputs[6] = 3.0 * pow2(-9); // both on the series branch
        let one = Wide::from_f64(1.0);
        for a in inputs {
            let lhs = tanh_wide(2.0 * a);
            let t = tanh_wide(a);
            let mut rhs = t.div(one.add(t.mul(t)));
            rhs.exp += 1; // 2t/(1 + t²): doubling is exact
            let d = lhs.sub(rhs).to_f64().abs();
            let v = lhs.to_f64().abs();
            assert!(
                d <= v * pow2(-178),
                "tanh 2a − 2t/(1 + t²) = {d:e} at a = {a:e}"
            );
        }
    }

    /// How often the fast path declines on a seeded sample: half log-uniform
    /// over the domain's exponent range, half uniform on (0, `X_SAT`). The
    /// fraction is a measured constant of this build; the assert is a loose
    /// ceiling that catches a fast path that has stopped accepting.
    #[test]
    fn tanh_fast_path_fraction_stays_small() {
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
                f64::from_bits((997 + next() % 31) << 52 | (next() & 0x000F_FFFF_FFFF_FFFF))
            } else {
                #[allow(
                    clippy::cast_precision_loss,
                    reason = "53 explicit bits survive the shift"
                )]
                let u = (next() >> 11) as f64 * pow2(-53);
                t::X_SAT * u
            };
            if !(t::X_TINY_T..t::X_SAT).contains(&a) {
                continue;
            }
            total += 1;
            if tanh_fast(a).is_none() {
                declined += 1;
            }
        }
        assert!(
            declined * 16 < total,
            "the fast path declined {declined} of {total}"
        );
    }

    /// The hard cases the accurate-path self-check runs: (input, tanh).
    static TANH_HARD: [(u64, u64); 12] = [
        (0x3E9E_0000_0000_00E1, 0x3E9D_FFFF_FFFF_FEAF), // run 78, the data's maximum
        (0x3EAE_0000_0000_0384, 0x3EAD_FFFF_FFFF_FABA), // run 72
        (0x3EBE_0000_0000_0E10, 0x3EBD_FFFF_FFFF_EAE8), // run 66
        (0x3EC6_8000_0000_17BB, 0x3EC6_7FFF_FFFF_DC68), // run 63
        (0x3ECE_0000_0000_3840, 0x3ECD_FFFF_FFFF_ABA0), // run 60
        (0x3FCA_C343_B179_FEC4, 0x3FCA_6124_99C5_3078), // run 59
        (0x3ED6_8000_0000_5EEC, 0x3ED6_7FFF_FFFF_719E), // run 57
        (0x4020_3289_AA10_45DB, 0x3FEF_FFFF_9CD0_3F79), // run 56
        (0x4001_375C_272D_441C, 0x3FEF_258B_CD57_2D2E), // run 56
        (0x4033_0FC1_931F_09C9, 0x3FEF_FFFF_FFFF_FFFF), // the largest input not rounding to 1 (tanh.wc)
        (0x3E4D_12ED_0AF1_A280, 0x3E4D_12ED_0AF1_A27F), // X_TINY_T, the first input off the shortcut
        (0x3FB0_0000_0000_0000, 0x3FAF_F559_97E0_30D7), // 2^-4, mid-domain
    ];
}
