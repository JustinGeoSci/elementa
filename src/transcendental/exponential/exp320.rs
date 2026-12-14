// src/transcendental/exponential/exp320.rs

//! eᵗ for a 320-bit t with |t| ≤ 746, as 2ⁿ times a 320-bit significand in
//! [1, 2), within 2⁻³⁰⁶ relative and not yet rounded: the exp kernel of
//! pow's accurate path. The caller rounds 2ⁿ·M once, at subnormal precision
//! where the result is subnormal, and decides overflow and underflow before
//! calling, so the bound on |t| is the caller's to prove.
//!
//! # Method
//!
//! With N = 2¹⁴ = 128·128,
//!
//! ```text
//! eᵗ = 2ⁿ · 2^(j₁/128) · 2^(j₂/N) · eʳ,   k = N·n + 128·j₁ + j₂,
//! r = t − k·ln 2/N,
//! ```
//!
//! since e^(a + b) = eᵃ·eᵇ and e^(k·ln 2/N) = 2^(k/N) (exp itself is IEEE
//! 754-2019 Table 9.1, p. 59). k is the nearest integer to t·N/ln 2 as
//! computed in doubles, RN(RN(t)·RN(N/ln 2)); each of the three roundings
//! is within 2⁻⁵³ relative, so for |t| ≤ 746 the computed product is within
//! 2⁻²⁷ of t·N/ln 2, and |r| ≤ (1/2 + 2⁻²⁷)·ln 2/N plus the reduction's own
//! error, under `EXP320_R_RADIUS` = 711·2⁻²⁵. |k| < 2²⁵.
//!
//! **ln 2/N in two words.** The first has at most 295 significant bits, so
//! k·`LN2_N_HI` is exact (k has at most 25); the second is the nearest
//! 320-bit number to the rest. A single word would leave |k| times its
//! error, near 2⁻²⁹⁶, in r.
//!
//! **Tables.** 2^(j₁/128) and 2^(j₂/N) at 320 bits, 128 entries each, each
//! the nearest 320-bit number to its value (the oracle suite proves it).
//!
//! **The series.** eʳ = Σ rᵏ/k! to degree 17 by Horner's rule, with the
//! 320-bit coefficients of the claim `exp_accurate_320` (2⁻³³⁰ absolute
//! over |r| ≤ 711·2⁻²⁵, proven by the bound checker's series route).
//!
//! **Normalization.** The product of the two table entries and the series
//! is a normalized 320-bit number in [2^(−1), 2); its exponent moves into n,
//! exactly, leaving M in [1, 2).
//!
//! # Error budget
//!
//! Every operation of the 320-bit number truncates by at most one unit in
//! the last place of its larger operand or its result (`wide320.rs`). The
//! terms below are relative errors of the result; they compose
//! multiplicatively, which the sum's slack covers.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_possible_wrap,
    reason = "k is an integer double with |k| < 2^25 for |t| <= 746, and the \
              indices are its low bits masked to 0..127; out of contract the \
              casts saturate or wrap and nothing panics"
)]

use super::exp::{SUM_SLACK, neg_pow2};
use super::exp320_tables as w;
use crate::arith::wide320::Wide320;
use crate::primitives::round::roundeven;

// ===========================================================================
// Error budget
// ===========================================================================

/// The reduction. t − k·hi truncates by at most 2⁻³¹⁹ times the larger of
/// |t| ≤ 746 and |k·hi| ≤ 746 + 2⁻¹⁵ (k·hi itself is exact); k·lo
/// (|k·lo| < 2²⁵·2⁻³⁰⁹) truncates by under 2⁻⁶⁰³, and subtracting it by
/// under 2⁻³¹⁹·2⁻¹⁵; the pair is within 2⁻³²⁰·2⁻³⁰⁹ of ln 2/N, times |k| <
/// 2²⁵. So r is within 2⁻³¹⁹·747 of t − k·ln 2/N, and eʳ within the same
/// relative error, with slack: 2⁻³¹⁹·748, about 2⁻³⁰⁹·⁵. This term
/// dominates the budget.
const EXP320_REDUCTION: f64 = neg_pow2(319) * 748.0;

/// The series' truncation: the claim C = `EXP320_POLY_BOUND` absolute,
/// against eʳ ≥ 1 − 2⁻¹⁵: at most C·(1 + 2⁻¹⁴).
const EXP320_SERIES: f64 = w::EXP320_POLY_BOUND * (1.0 + neg_pow2(14));

/// Horner's rule over 18 coefficients, acc ← acc·r + cₖ. The last step's
/// two truncations are under 2⁻³¹⁹·(1 + 2⁻¹⁵) (the addition of c₀ = 1 to a
/// term below 2⁻¹⁵); an error made k steps earlier reaches the result
/// multiplied by |r|ᵏ ≤ 2⁻¹⁵·⁵ᵏ, each under 2⁻³¹⁹·1.01: in all under
/// 2⁻³¹⁹·1.0001, against eʳ ≥ 1 − 2⁻¹⁵. Bounded by 2⁻³¹⁹·1.01.
const EXP320_HORNER: f64 = neg_pow2(319) * 1.01;

/// The two table entries, each within 2⁻³²⁰ relative of its value.
const EXP320_TABLE: f64 = 2.0 * neg_pow2(320);

/// The two products (the entries' product, then its product with the
/// series), each truncating by under 2⁻³¹⁹ relative.
const EXP320_PRODUCTS: f64 = 2.0 * neg_pow2(319);

/// The kernel's relative error: the sum of its terms (about 2⁻³⁰⁹·⁴).
pub(in crate::transcendental) const EXP320_TOTAL: f64 =
    EXP320_REDUCTION + EXP320_SERIES + EXP320_HORNER + EXP320_TABLE + EXP320_PRODUCTS;

/// The kernel's stated bound: 2⁻³⁰⁶ relative.
pub(in crate::transcendental) const EXP320_EPS: f64 = neg_pow2(306);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP320_BUDGET_HOLDS: () = assert!(EXP320_TOTAL * SUM_SLACK <= EXP320_EPS);

// ===========================================================================
// The kernel
// ===========================================================================

/// The reduction: (k, r) with k the nearest integer to t·N/ln 2 as computed
/// in doubles and r = t − k·ln 2/N within the reduction term above.
#[inline]
const fn exp320_reduce(t: Wide320) -> (i64, Wide320) {
    let kf = roundeven(t.to_f64() * w::INV_LN2_N);
    let kw = Wide320::from_f64(kf);
    let r = t.sub(kw.mul(w::LN2_N_HI)).sub(kw.mul(w::LN2_N_LO));
    (kf as i64, r)
}

/// eʳ for |r| ≤ 711·2⁻²⁵: Σ rᵏ/k! to degree 17 by Horner's rule, the
/// polynomial of the claim `exp_accurate_320`.
#[inline]
const fn exp_series_320(r: Wide320) -> Wide320 {
    let mut k = w::EXP320_DEGREE;
    let mut acc = w::EXP_W320[k];
    while k > 0 {
        k -= 1;
        acc = acc.mul(r).add(w::EXP_W320[k]);
    }
    acc
}

/// eᵗ for a 320-bit t with |t| ≤ 746, as (n, M) with eᵗ = 2ⁿ·M·(1 + η),
/// M in [1, 2) and |η| ≤ `EXP320_EPS` = 2⁻³⁰⁶ (`EXP320_TOTAL`, about
/// 2⁻³⁰⁹·⁴, is the proven figure). Not rounded. The bound on |t| is
/// debug-asserted; out of contract the result is meaningless but nothing
/// panics in a release build.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "t, k, r, n, m: the module doc's notation"
)]
pub(in crate::transcendental) const fn exp_320(t: Wide320) -> (i32, Wide320) {
    debug_assert!(t.to_f64().abs() <= 746.0, "exp_320 needs |t| <= 746");
    let (k, r) = exp320_reduce(t);
    let j2 = (k & 127) as usize;
    let j1 = ((k >> 7) & 127) as usize;
    let mut m = w::T1_W320[j1].mul(w::T2_W320[j2]).mul(exp_series_320(r));
    let n = ((k >> 14) as i32).wrapping_add(m.exp);
    m.exp = 0;
    (n, m)
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{EXP320_EPS, exp_320, exp320_reduce};
    use crate::arith::wide320::Wide320;
    use crate::transcendental::exponential::exp320_tables as w;
    use crate::transcendental::logarithmic::log320::tests::rel;
    use crate::transcendental::logarithmic::log320::{LOG320_EPS, log_320};

    /// 2ⁿ·M as one 320-bit number, M in [1, 2) as the kernel promises.
    fn value(n: i32, m: Wide320) -> Wide320 {
        Wide320 {
            sign: false,
            limbs: m.limbs,
            exp: n,
        }
    }

    /// Every reference value (mpmath at 800 bits): t = 0, ±745, ±709.8 and
    /// |t| near 746 where |k| is largest, t at the half-integers of
    /// t·N/ln 2 for every j₂ (with varied j₁ and n), where k's choice is
    /// ambiguous and |r| is near its radius, tiny |t| (some below any
    /// double), exp's worst cases, and random 320-bit t. Each within 2⁻³⁰⁶,
    /// with M in [1, 2).
    #[test]
    fn exp_320_matches_the_reference_values() {
        let mut worst = 0.0_f64;
        for &(t, n, want) in &w::EXP320_REFERENCE {
            let (gn, gm) = exp_320(t);
            assert_eq!(gm.exp, 0, "M in [1, 2) at t = {:e}", t.to_f64());
            let r = rel(value(gn, gm), value(n, want));
            worst = worst.max(r);
            assert!(r <= EXP320_EPS, "exp_320({:e}) off by {r:e}", t.to_f64());
        }
        assert!(worst > 0.0, "the comparison is not vacuous");
        let (n0, m0) = exp_320(Wide320::ZERO);
        assert!(
            n0 == 0 && m0.limbs == Wide320::from_f64(1.0).limbs,
            "e^0 = 1"
        );
    }

    /// The reduction stays within the series' radius at every reference
    /// input, the half-integers of t·N/ln 2 among them, and the index
    /// arithmetic covers every j₂.
    #[test]
    fn exp_320_reduction_stays_within_its_radius() {
        let mut seen = [false; 128];
        for &(t, _, _) in &w::EXP320_REFERENCE {
            let (k, r) = exp320_reduce(t);
            assert!(
                r.to_f64().abs() <= w::EXP320_R_RADIUS,
                "|r| = {:e} at t = {:e}",
                r.to_f64(),
                t.to_f64()
            );
            seen[usize::try_from(k & 127).expect("j2")] = true;
        }
        assert!(seen.iter().all(|&s| s), "every j2 is reached");
    }

    /// exp's worst cases (Lefèvre–Muller 2003, Table 4, p. 14, and the
    /// further cases `exp` names) round correctly from 2ⁿ·M, the subnormal
    /// result included: one rounding of the 320-bit value.
    #[test]
    fn exp_320_rounds_the_worst_cases_correctly() {
        for (x, want) in [
            (0xBE4E_D318_EFB6_27EA_u64, 0x3FEF_FFFF_F84B_39C5_u64),
            (0xBD14_0000_0000_0032, 0x3FEF_FFFF_FFFF_FF60),
            (0xBCC0_0000_0000_0001, 0x3FEF_FFFF_FFFF_FFFC),
            (0x3CAF_FFFF_FFFF_FFFF, 0x3FF0_0000_0000_0001),
            (0x3D1F_FFFF_FFFF_FF80, 0x3FF0_0000_0000_0080),
            (0x3D21_FFFF_FFFF_FFAF, 0x3FF0_0000_0000_0090),
            (0x4018_3D4B_CDEB_B3F4, 0x407A_C50B_409C_8AEE),
            (0xC086_CE13_3F9C_FF09, 0x0000_0000_0024_3EE1),
        ] {
            let (n, m) = exp_320(Wide320::from_f64(f64::from_bits(x)));
            assert_eq!(value(n, m).to_f64().to_bits(), want, "exp_320 at {x:#018X}");
        }
    }

    /// `exp_320(log_320(x))` = x within the sum of the two bounds and log x's
    /// magnitude (an error ε in t = ln x moves eᵗ by |ln x|·ε), on doubles
    /// spread over the range where |ln x| ≤ 746, those just below a power
    /// of two (where M's normalization moves n) and those next to 1.
    #[test]
    fn exp_320_inverts_log_320() {
        let mut state = 0x5EED_0000_0000_0320_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        let fixed = [
            1.0,
            f64::from_bits(0x3FEF_FFFF_FFFF_FFFF),
            f64::from_bits(0x3FF0_0000_0000_0001),
            f64::from_bits(0x3FFF_FFFF_FFFF_FFFF),
            f64::from_bits(0x401F_FFFF_FFFF_FFFF),
            f64::from_bits(0x3FDF_FFFF_FFFF_FFFF),
            f64::from_bits(0x7FEF_FFFF_FFFF_FFFF),
            f64::from_bits(0x0000_0000_0000_0001),
            f64::from_bits(0x0010_0000_0000_0000),
            1.0e300,
            1.0e-300,
        ];
        let random = (0..512).map(|_| f64::from_bits(1 + next() % 0x7FEF_FFFF_FFFF_FFFF));
        let xs = fixed.into_iter().chain(random);
        for x in xs {
            let l = log_320(x);
            let (n, m) = exp_320(l);
            let back = value(n, m);
            let bound = EXP320_EPS + LOG320_EPS * l.to_f64().abs().max(1.0) * 1.01;
            let r = rel(back, Wide320::from_f64(x));
            assert!(r <= bound, "exp(log x) off by {r:e} at x = {x:e}");
        }
    }
}
