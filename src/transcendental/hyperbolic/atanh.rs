// src/transcendental/hyperbolic/atanh.rs

//! The inverse hyperbolic tangent `atanh(x) = ½·log((1 + x)/(1 − x))`,
//! correctly rounded over the whole domain, computed as ½·log1p(w) with
//! w = 2a/(1 − a) from the log kernels.
//!
//! # Method (Ziv's two steps)
//!
//! atanh is odd, so a = |x|, and for 0 < a < 1 the definition (IEEE
//! 754-2019 Table 9.1 (continued), p. 60) is rewritten as
//!
//! ```text
//! atanh a = ½·log((1 + a)/(1 − a)) = ½·log1p(w),   w = 2a/(1 − a),
//! ```
//!
//! since (1 + a)/(1 − a) = 1 + 2a/(1 − a). w is a quotient of positive
//! quantities and log1p's condition number is at most 1 for w > 0, so w's
//! relative error reaches the result undamped at worst, and nothing
//! cancels: 1 − a is formed exactly.
//!
//! **Fast path.** D = 1 − a by `two_sum(1, −a)`, exact as a double-double
//! (for a ≥ 1/2 Sterbenz's lemma makes it one double); w = 2a/D by the
//! double-double division (2a is exact); then the shared double-double-
//! argument log1p kernel, halved exactly. w runs from about 2a near 0 up to
//! 2⁵⁴ at a = 1 − 2⁻⁵³. Ziv's test with ε = 2⁻⁶³.
//!
//! **Accurate path.** The same steps in the 192-bit number: 1 − a is exact
//! there (a's last bit is at or above 2⁻⁷⁹), w = 2a/(1 − a) by the 192-bit
//! division, log1p(w) by the shared 192-bit-argument kernel, halved. Within
//! 2⁻¹⁶⁷, rounded once.
//!
//! # Correct rounding
//!
//! An accepted fast result is correctly rounded: the bound is rigorous and the
//! test exact. The accurate path is within 2⁻¹⁶⁷ relative. CORE-MATH's
//! `atanh.wc` (commit `fd1314b1`, lines 21–36) lists every input with at least
//! 43 identical bits after the rounding bit for 0x1.d12ed0af1a27fp−27 ≤ |x| <
//! 1, from a finished `BaCSeL` search (`-m 44`); its note (4) states the
//! largest run, 72, at 0x1.dfffffffffabap−21, which needs 2^−(54 + 72 + 1),
//! inside the target. The domain runs to 1, where atanh has its poles, so the
//! only gap is the tiny one:
//!
//! - **|x| < `X_TINY_AT` rounds to x.** For 0 < x < 1/2 the series puts
//!   atanh x − x strictly between x³/3 and x³/3 + x⁵/4, so the result lies
//!   **above** x, and the gap that binds is the one to the next double up,
//!   a full ulp(x) even at a power of two: there is no halved gap. In the
//!   binade [2⁻²⁷, 2⁻²⁶) the demand atanh x − x < 2⁻⁸⁰ holds up to near
//!   ∛3·2^(−80/3), and with room to spare in every lower binade. Subnormal
//!   x: x³/3 is far below half an ulp. No tie is possible: atanh x is
//!   irrational at every nonzero double. `X_TINY_AT` is the generator's
//!   first double that does not round to itself, and it equals `atanh.wc`'s
//!   range start, whose first input is itself a listed worst case; the
//!   file's note (2) proves the same bound. The seam tests check the 32
//!   doubles on each side. Negative x follows by oddness.
//!
//! The bounds are sums of named terms below, checked at compile time; the
//! only polynomial terms are the log kernels', inside their exported totals.
//!
//! # Special values
//!
//! `atanh(NaN)` is the canonical NaN; `atanh(±0) = ±0`; `atanh(±1) = ±∞`;
//! for |x| > 1, ±∞ included, the canonical NaN; for |x| < `X_TINY_AT`,
//! exactly x.

use super::asinh_atanh_tables as t;
use crate::arith::dd::Dd;
use crate::arith::eft::two_sum;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};
use crate::transcendental::logarithmic::log1p::{
    LOG1P_DD_TOTAL, LOG1P_WIDE_ARG_TOTAL, log1p_dd, log1p_wide_arg,
};

// ===========================================================================
// Error budgets
// ===========================================================================

/// The fast path's stated relative bound, the ε the rounding test uses.
const ATANH_FAST_REL: f64 = neg_pow2(63);

/// The fast path's w, relative: D and 2a are exact, so w carries only the
/// double-double division's 16u² (its precondition holds: 2a is in
/// [2⁻²⁶, 2), D in [2⁻⁵³, 1), and the quotient and every intermediate between
/// 2⁻¹⁰⁶ and 2⁵⁵). log1p's condition number ≤ 1 carries it to the result.
/// Bounded by 2⁻¹⁰².
const FAST_W: f64 = neg_pow2(102);

/// The fast path's total relative error; halving is exact.
const FAST_TOTAL: f64 = FAST_W + LOG1P_DD_TOTAL;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const FAST_BUDGET_HOLDS: () = assert!(FAST_TOTAL * SUM_SLACK <= ATANH_FAST_REL);

/// The accurate path's w, relative, for a double a: 1 − a and 2a are exact,
/// so w carries the 192-bit division's 2⁻¹⁸⁷ alone.
const ACC_W: f64 = neg_pow2(187);

/// The accurate path's total relative error before the one rounding.
const ACC_TOTAL: f64 = ACC_W + LOG1P_WIDE_ARG_TOTAL;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ACC_BUDGET_HOLDS: () = assert!(ACC_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for `atanh`: its largest run on the completeness
/// domain is 72, which needs 2^−(54 + 72 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ATANH_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 72 + 1));

// ===========================================================================
// The function
// ===========================================================================

/// The inverse hyperbolic tangent.
#[must_use]
pub const fn atanh(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x3FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN, |x| > 1, ±∞
    }
    if abs == 0x3FF0_0000_0000_0000 {
        return if bits >> 63 == 1 {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        }; // atanh(±1) = ±∞
    }
    if abs < t::X_TINY_AT.to_bits() {
        return x; // |x| < X_TINY_AT: atanh x rounds to x (keeps ±0, subnormals)
    }
    let a = f64::from_bits(abs);
    let r = if let Some(r) = atanh_fast(a) {
        r
    } else {
        atanh_wide(Wide::from_f64(a)).to_f64()
    };
    if bits >> 63 == 1 { -r } else { r } // odd: negation is exact
}

/// The fast path for a = |x| in [`X_TINY_AT`, 1).
#[inline]
const fn atanh_fast(a: f64) -> Option<f64> {
    let (dh, dl) = two_sum(1.0, -a); // 1 − a exactly, a normalized pair
    let w = Dd::from_f64(2.0 * a).div(Dd { hi: dh, lo: dl });
    round_dd(log1p_dd(w).scale(0.5), ATANH_FAST_REL)
}

/// atanh a for a 192-bit a in (0, 1), before the final rounding, within
/// `ACC_TOTAL` relative when a is a double (exact). The result is at least
/// 2⁻²⁷ and below 19, always normal.
#[inline]
pub(in crate::transcendental) const fn atanh_wide(a: Wide) -> Wide {
    let d = Wide::from_f64(1.0).sub(a);
    let mut two_a = a;
    two_a.exp += 1; // exact
    let mut r = log1p_wide_arg(two_a.div(d));
    r.exp -= 1; // halving, exact
    r
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{atanh_fast, atanh_wide};
    use crate::arith::wide::Wide;
    use crate::transcendental::hyperbolic::asinh_atanh_tables as t;

    /// 2^k as a double, for |k| ≤ 1022.
    fn pow2(k: i32) -> f64 {
        f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
    }

    /// The deepest cases of the CORE-MATH data, the threshold double, and
    /// the doubles next to 1, evaluated **through the accurate path alone**.
    #[test]
    fn atanh_accurate_path_alone_decides_the_worst_cases() {
        for &(x, want) in &ATANH_HARD {
            let got = atanh_wide(Wide::from_f64(f64::from_bits(x)))
                .to_f64()
                .to_bits();
            assert_eq!(got, want, "accurate atanh at {x:#018X}");
        }
    }

    /// The accurate kernel against atanh(2a/(1 + a²)) = 2·atanh a, the left
    /// side on a 192-bit argument b. b's error (a² and 1 + a² truncated, the
    /// division's 2⁻¹⁸⁷) is under 2⁻¹⁸⁶·⁵ relative, and reaches atanh b
    /// scaled by b/((1 − b²)·atanh b), at most 31 for a ≤ 0.9; each side's
    /// kernel is within about 2⁻¹⁸⁰; so the sides agree to 2⁻¹⁷⁶ unless a step
    /// is wrong. The arguments put w on both of the kernel's branches and
    /// move it by orders of magnitude between the sides, so a shortened
    /// reciprocal or a lost term does not cancel.
    #[test]
    fn atanh_accurate_kernel_meets_the_doubling_identity() {
        let one = Wide::from_f64(1.0);
        for a in [3.0 * pow2(-12), 0.001_7, 0.013, 0.3, 0.75, 0.9] {
            let aw = Wide::from_f64(a);
            let mut two_a = aw;
            two_a.exp += 1;
            let b = two_a.div(one.add(aw.mul(aw)));
            let lhs = atanh_wide(b);
            let mut rhs = atanh_wide(aw);
            rhs.exp += 1;
            let d = lhs.sub(rhs).to_f64().abs();
            let v = lhs.to_f64().abs();
            assert!(
                d <= v * pow2(-176),
                "atanh(2a/(1+a²)) − 2·atanh a = {d:e} at a = {a:e}"
            );
        }
    }

    /// The accurate path alone against values that come from no kernel of
    /// ours: `atanh` at the generator's three reference arguments, computed by
    /// mpmath at 400 bits and rounded to the 192-bit format (within 2⁻¹⁹¹
    /// relative, which the oracle suite proves). The arguments 2⁻¹⁰, ½, and 1 − 2⁻⁵³ put w below and above the log1p switch and near 2⁵⁴. The path lies
    /// within `ACC_TOTAL` of the true value, under 2⁻¹⁸⁰ (asserted below),
    /// the constant within 2⁻¹⁹¹, and the subtraction forming the difference
    /// truncates by 2⁻¹⁹¹ of it, so the two agree to under 2⁻¹⁷⁹·⁹; the check
    /// asks for 2⁻¹⁷⁸. It sees what the doubling identity cannot: an error
    /// that scales every accurate result by the same factor 1 + δ leaves
    /// f(y) = 2·f(a) intact, but moves each value here by δ.
    #[test]
    fn atanh_accurate_path_matches_the_reference_values() {
        assert!(
            super::ACC_TOTAL <= pow2(-180),
            "the accurate budget no longer fits the tolerance's derivation"
        );
        for (&a, want) in t::ATANH_REF_ARGS.iter().zip(t::ATANH_REF_VALUES.iter()) {
            let got = atanh_wide(Wide::from_f64(a));
            let d = got.sub(*want);
            // |d| < 2^(d.exp + 1) and |want| ≥ 2^want.exp, so d.exp ≤
            // want.exp − 179 gives |d| < 2⁻¹⁷⁸·|want|.
            assert!(
                d.is_zero() || d.exp <= want.exp - 179,
                "accurate atanh at {a:e}: difference 2^{} against 2^{}",
                d.exp,
                want.exp
            );
        }
    }

    /// How often the fast path declines on a seeded sample: half log-uniform
    /// over [2⁻²⁷, 1/2), half uniform on (0, 1). A measured constant of this
    /// build; the assert is a loose ceiling.
    #[test]
    fn atanh_fast_path_fraction_stays_small() {
        let mut state = 0x5EED_0000_0000_0007_u64;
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
                f64::from_bits((996 + next() % 26) << 52 | (next() & 0x000F_FFFF_FFFF_FFFF))
            } else {
                #[allow(
                    clippy::cast_precision_loss,
                    reason = "53 explicit bits survive the shift"
                )]
                let u = (next() >> 11) as f64 * pow2(-53);
                u
            };
            if !(t::X_TINY_AT..1.0).contains(&a) {
                continue;
            }
            total += 1;
            if atanh_fast(a).is_none() {
                declined += 1;
            }
        }
        assert!(
            declined * 16 < total,
            "the fast path declined {declined} of {total}"
        );
    }

    /// The hard cases the accurate-path self-check runs: (input, atanh).
    static ATANH_HARD: [(u64, u64); 10] = [
        (0x3EAD_FFFF_FFFF_FABA, 0x3EAE_0000_0000_0384), // run 72, the data's maximum
        (0x3EBD_FFFF_FFFF_EAE8, 0x3EBE_0000_0000_0E10), // run 66
        (0x3ECD_FFFF_FFFF_ABA0, 0x3ECE_0000_0000_3840), // run 60
        (0x3ED6_7FFF_FFFF_719E, 0x3ED6_8000_0000_5EEC), // run 57
        (0x3F34_4702_7C85_7B99, 0x3F34_4702_8760_A5F2), // deep, near 2^-12
        (0x3F35_AD06_9021_CDCA, 0x3F35_AD06_9D64_9057), // deep, near 2^-12
        (0x3E4D_12ED_0AF1_A27F, 0x3E4D_12ED_0AF1_A280), // X_TINY_AT, the first input off the shortcut
        (0x3FEF_FFFF_FFFF_FFFF, 0x4032_B708_8723_20E2), // 1 - 2^-53, where w is largest
        (0x3FEF_FFFF_FFFF_FFFE, 0x4032_5E4F_7B27_37FA), // 1 - 2^-52
        (0x3FE0_0000_0000_0000, 0x3FE1_93EA_7AAD_030B), // 1/2
    ];
}
