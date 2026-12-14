// src/transcendental/logarithmic/log320.rs

//! ln x for a positive finite double as a 320-bit number, within 2⁻³⁰⁶
//! relative: the log kernel of pow's accurate path, which multiplies it by
//! y and passes it to the 320-bit exp kernel. Nothing here rounds to a
//! double; the caller does, once.
//!
//! # Method
//!
//! **First level.** `log`'s own reduction, unchanged: x = 2ᵉ·m with m in
//! [√2/2, √2) (a subnormal x scaled by 2⁵⁴ first), and m's top fraction bits
//! pick one of `log`'s 129 multipliers rⱼ, each of at most nine significant
//! bits, so that z₁ = m·rⱼ − 1 lies in [−74.5·2⁻¹⁴, 2⁻⁷].
//!
//! **Second level.** z₁'s leading bits pick a second multiplier:
//! i = roundeven((RN(m·rⱼ) − 1)·2¹⁴), offset to start at 0, and qᵢ is the
//! nearest multiple of 2⁻¹⁶ to 1/(1 + i·2⁻¹⁴), of at most 17 significant
//! bits. Then
//!
//! ```text
//! log x = e·ln 2 − log rⱼ − log qᵢ + log1p(z₂),   z₂ = m·rⱼ·qᵢ − 1,
//! ```
//!
//! the reduction identity applied twice (IEEE 754-2019 Table 9.1, p. 59 for
//! log itself). RN(m·rⱼ) − 1 is exact (Sterbenz's lemma: the product is
//! within 2⁻⁷ of 1) and so is its scaling by 2¹⁴, so the index is a fixed
//! function of x. It differs from z₁·2¹⁴ by at most 2⁻³⁹ (the product's
//! rounding), so z₁ lies within 2⁻¹⁵ + 2⁻⁵³ of its index's center, and the
//! generator proved |z₂| ≤ 2⁻¹⁴ over every such interval (the largest is
//! about 2⁻¹⁴·⁶⁸); the oracle suite re-proves it.
//!
//! **Exactness.** m has 53 significant bits and rⱼ at most nine, so m·rⱼ is
//! exact at 320 bits; times qᵢ it has at most 79, and since the product is
//! within 2⁻¹⁴ of 1 its bits run from 2⁰ down to at most 2⁻⁷⁹: subtracting
//! 1 is exact too. z₂ is exact.
//!
//! **Near 1 nothing cancels.** The two first-level entries next to m = 1
//! have rⱼ = 1, and the second-level entry around z₁ = 0 has qᵢ = 1, each
//! with an exactly zero table term. Where both apply (e = 0 and
//! |x − 1| ≤ 2⁻¹⁵), z₂ = x − 1 exactly and ln x is the series alone, with
//! full relative precision.
//!
//! **The series.** log1p(z₂) = Σ (−1)^(k+1) z₂ᵏ/k to degree 22 by Horner's
//! rule, with the 320-bit coefficients of the claim `log_accurate_320`
//! (2⁻³²⁶ absolute over |z| ≤ 2⁻¹⁴, proven by the bound checker's series
//! route, so |E(z)| ≤ C·|z|/R as for `log`'s claims).
//!
//! **ln 2 in two words.** The first has at most 300 significant bits, so
//! e·`LN2_W320_HI` is exact for |e| < 2¹¹ (here |e| ≤ 1077); the second is
//! the nearest 320-bit number to the rest, so the pair is within 2⁻⁶²⁰ of
//! ln 2.
//!
//! # Error budget
//!
//! Every operation of the 320-bit number truncates by at most one unit in
//! the last place of its larger operand or its result (`wide320.rs`):
//! below 2⁻³¹⁹·(|a| + |b|) for a sum and 2⁻³¹⁹·|ab| for a product. The
//! budget is relative to ln x and splits by how small ln x can be:
//! - (A) e ≠ 0: |ln x| ≥ |e|·ln 2 − ln 2/2 ≥ |e|·ln 2/2.
//! - (B) e = 0, rⱼ ≠ 1: |ln x| ≥ 2⁻⁸ (as `log` derives).
//! - (C) e = 0, rⱼ = 1, qᵢ ≠ 1: the index is off center, so
//!   |RN(m) − 1| > 2⁻¹⁵, |z₁| > 2⁻¹⁵ − 2⁻⁵³ and |ln x| = |log1p(z₁)| ≥
//!   2⁻¹⁵·(1 − 2⁻¹³) (`L_C` below).
//! - (D) e = 0, rⱼ = 1, qᵢ = 1: ln x = log1p(z₂), z₂ = x − 1.
//!
//! The named terms below take the largest of the four cases each.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::cast_possible_wrap,
    reason = "the index is roundeven of a value in [-74.5, 128] plus 74, so in \
              0..=202; e is in ±1077, exact as a double"
)]

use super::log::reduce;
use super::log_tables as t;
use super::log320_tables as w;
use crate::arith::wide320::Wide320;
use crate::primitives::round::roundeven;
use crate::transcendental::exponential::exp::{SUM_SLACK, neg_pow2};

// ===========================================================================
// Error budget
// ===========================================================================

/// The smallest |ln x| in case (C): 2⁻¹⁵·(1 − 2⁻¹³).
const L_C: f64 = neg_pow2(15) * (1.0 - neg_pow2(13));

/// The series' truncation (the claim C = `LOG320_POLY_BOUND`, R = 2⁻¹⁴).
/// (D): |E| ≤ C·|z₂|/R and |log1p(z₂)| ≥ |z₂|·(1 − 2⁻¹⁴), so at most
/// (C/R)·(1 + 2⁻¹³). (C): |E| ≤ C against `L_C`. (B): 2⁸·C. (A): below 3C.
/// Case (C) is the largest, about 2⁻³¹¹.
const LOG320_SERIES: f64 = {
    let d = w::LOG320_POLY_BOUND / w::LOG320_Z2_RADIUS * (1.0 + neg_pow2(13));
    let c = w::LOG320_POLY_BOUND / L_C;
    if d > c { d } else { c }
};

/// Horner's rule over 21 steps, acc ← acc·z₂ + cₖ, then the product by z₂.
/// Each step's two truncations are under 2⁻³¹⁹·1.01 (|cₖ| ≤ 1, |acc| ≤
/// 1.0001, |acc·z₂| < 2⁻¹³), and an error made at step k reaches the last
/// accumulator multiplied by |z₂|^(k−1) ≤ 2⁻¹⁴⁽ᵏ⁻¹⁾: under 2⁻³¹⁹·1.0101 in
/// all, against a last accumulator of at least 1 − 2⁻¹⁴·⁹. The final
/// product adds 2⁻³¹⁹: under 2⁻³¹⁹·2.02 relative to the series' value. That
/// value is at most |log1p(z₂)| ≤ 2⁻¹⁴·(1 + 2⁻¹⁴), which is under 2.001
/// times |ln x| in case (C), at most |ln x| in (D), and far smaller in (A)
/// and (B): under 2⁻³¹⁹·4.05, about 2⁻³¹⁷.
const LOG320_HORNER: f64 = neg_pow2(319) * 4.05;

/// The table terms: each −log rⱼ and −log qᵢ is the nearest 320-bit number
/// to its value (the oracle suite proves it), within 2⁻³²⁰ relative;
/// |−log rⱼ| < 0.36 and |−log qᵢ| < 2⁻⁶. (B): 0.38·2⁻³²⁰·2⁸. (C): rⱼ = 1
/// and −log rⱼ is exactly 0, so 2⁻⁶·2⁻³²⁰ against `L_C`. (A): under
/// 0.38·2⁻³²⁰ against 0.346. (D): both terms are exactly 0. Case (C) is
/// the largest, about 2⁻³¹¹.
const LOG320_TABLE: f64 = {
    let b = 0.38 * 256.0 * neg_pow2(320);
    let c = neg_pow2(6) * neg_pow2(320) / L_C;
    if b > c { b } else { c }
};

/// e·ln 2: e·`LN2_W320_HI` is exact, e·`LN2_W320_LO` truncates by under
/// 2⁻³¹⁹·2¹¹·2⁻³⁰⁰, and the pair's own error times |e| is under 2⁻⁶⁰⁹, all
/// against |ln x| ≥ 0.346 in case (A) (e = 0 makes the term exactly 0):
/// bounded by 2⁻⁵⁸⁰.
const LOG320_LN2: f64 = neg_pow2(580);

/// The four sums, in the kernel's order: u = −log qᵢ + log1p(z₂), v =
/// −log rⱼ + u, e·ln 2 = (e·hi) + (e·lo), and the result (e·ln 2) + v.
/// Their truncations are under 2⁻³¹⁹ times: 2⁻⁶ + 2⁻¹⁴·1.0001 for u, 0.37
/// for v, |e|·0.6932 for e·ln 2, and |e|·0.6932 + 0.36 for the result.
/// (A): under 2⁻³¹⁹·(0.75/0.346 + 4.01) < 2⁻³¹⁹·6.2. (B): e·ln 2 is 0 and
/// adding 0 is exact, so 2⁻³¹⁹·0.39·2⁸. (C): −log rⱼ is 0, so only u's
/// truncation counts, against `L_C`. (D): every operand but the series is
/// 0. Case (C) is the largest, about 2⁻³¹⁰.
const LOG320_SUM: f64 = {
    let b = 0.39 * 256.0 * neg_pow2(319);
    let c = (neg_pow2(6) + neg_pow2(14) * 1.0001) * neg_pow2(319) / L_C;
    if b > c { b } else { c }
};

/// The kernel's relative error, relative to ln x, for every positive finite
/// x: the sum of its terms (about 2⁻³⁰⁹). The reduction is exact.
pub(in crate::transcendental) const LOG320_TOTAL: f64 =
    LOG320_SERIES + LOG320_HORNER + LOG320_TABLE + LOG320_LN2 + LOG320_SUM;

/// The kernel's stated bound: 2⁻³⁰⁶ relative.
pub(in crate::transcendental) const LOG320_EPS: f64 = neg_pow2(306);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const LOG320_BUDGET_HOLDS: () = assert!(LOG320_TOTAL * SUM_SLACK <= LOG320_EPS);

/// The budget in case (A) alone, e ≠ 0, where no term is divided by a small
/// |ln x|: the series under 3C, Horner's rule far smaller, the tables
/// under 0.38·2⁻³²⁰/0.346, and the sums under 2⁻³¹⁹·6.2. About 2⁻³¹⁶; the
/// self-checks hold the kernel to it at large |e|, where a short ln 2
/// would show.
#[cfg(test)]
pub(in crate::transcendental) const LOG320_TOTAL_E_NONZERO: f64 = 3.0 * w::LOG320_POLY_BOUND
    + neg_pow2(319) * 0.01
    + 1.1 * neg_pow2(320)
    + LOG320_LN2
    + neg_pow2(319) * 6.2;

// ===========================================================================
// The kernel
// ===========================================================================

/// The second-level index: roundeven((RN(m·rⱼ) − 1)·2¹⁴), offset by
/// `LEVEL2_CENTER` to start at 0. Both operations before the rounding are
/// exact (see the module doc).
#[inline]
const fn level2_index(m: f64, j: usize) -> usize {
    let p = m * t::R[j];
    (roundeven((p - 1.0) * w::LEVEL2_SCALE) as i64 + w::LEVEL2_CENTER) as usize
}

/// z₂ = m·rⱼ·qᵢ − 1, exactly (see the module doc).
#[inline]
const fn level2_z(m: f64, j: usize, i: usize) -> Wide320 {
    Wide320::from_f64(m)
        .mul(Wide320::from_f64(t::R[j]))
        .mul(Wide320::from_f64(w::Q2[i]))
        .sub(Wide320::from_f64(1.0))
}

/// log1p(z) for |z| ≤ 2⁻¹⁴: Σ (−1)^(k+1) zᵏ/k to degree 22 by Horner's
/// rule, the polynomial of the claim `log_accurate_320`.
#[inline]
const fn log1p_series_320(z: Wide320) -> Wide320 {
    let mut k = w::LOG320_DEGREE;
    let mut acc = w::LOG1P_W320[k];
    while k > 1 {
        k -= 1;
        acc = acc.mul(z).add(w::LOG1P_W320[k]);
    }
    acc.mul(z)
}

/// ln x for a positive finite double, subnormals included, as a 320-bit
/// number within `LOG320_EPS` = 2⁻³⁰⁶ relative (`LOG320_TOTAL`, about
/// 2⁻³⁰⁹, is the proven figure). ln 1 is exactly zero. NaN, infinities,
/// zero, and negative inputs are the caller's to handle first.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "x, e, m, j, i, u, v: the module doc's notation"
)]
pub(in crate::transcendental) const fn log_320(x: f64) -> Wide320 {
    let (e, m, j) = reduce(x);
    let i = level2_index(m, j);
    let z2 = level2_z(m, j, i);
    let u = w::NLR2_W320[i].add(log1p_series_320(z2));
    let v = w::NLR1_W320[j].add(u);
    let ef = Wide320::from_f64(e as f64);
    let eln2 = ef.mul(w::LN2_W320_HI).add(ef.mul(w::LN2_W320_LO));
    eln2.add(v)
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
pub(in crate::transcendental) mod tests {
    use super::{
        LOG320_EPS, LOG320_TOTAL_E_NONZERO, level2_index, level2_z, log_320, log1p_series_320,
    };
    use crate::arith::wide320::Wide320;
    use crate::transcendental::logarithmic::log::reduce;
    use crate::transcendental::logarithmic::log_tables as t;
    use crate::transcendental::logarithmic::log320_tables as w;

    /// |a − b| / |b| as a double (b nonzero), computed at 320 bits after
    /// scaling both by the same power of two, so that neither the values nor
    /// their difference leave the range of a double: the difference of two
    /// values within 2⁻³⁰⁰ of each other is exact or nearly so, and only its
    /// size matters.
    pub(in crate::transcendental) fn rel(mut a: Wide320, mut b: Wide320) -> f64 {
        let s = b.exp;
        a.exp -= s;
        b.exp -= s;
        (a.sub(b).to_f64() / b.to_f64()).abs()
    }

    /// 2^k as a double, for |k| ≤ 1022.
    fn pow2(k: i32) -> f64 {
        f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
    }

    /// Every reference value (mpmath at 800 bits, rounded to 320): the
    /// first-level boundaries across binades, every reachable second-level
    /// boundary, large |e| and the scaling seam, the doubles next to 1, and
    /// Lefèvre and Muller's worst cases. Each within 2⁻³⁰⁶, and within the
    /// tighter case-(A) budget where e ≠ 0. ln 1 is exactly zero.
    #[test]
    fn log_320_matches_the_reference_values() {
        assert!(log_320(1.0).is_zero(), "ln 1 = 0 exactly");
        let mut worst = 0.0_f64;
        for &(xb, want) in &w::LOG320_REFERENCE {
            let x = f64::from_bits(xb);
            let got = log_320(x);
            let r = rel(got, want);
            worst = worst.max(r);
            let (e, _, _) = reduce(x);
            let bound = if e == 0 {
                LOG320_EPS
            } else {
                LOG320_TOTAL_E_NONZERO
            };
            assert!(r <= bound, "log_320({x:e}) off by {r:e} relative");
        }
        assert!(worst > 0.0, "the comparison is not vacuous");
    }

    /// Lefèvre and Muller's worst cases for log (2003, Table 5, p. 15) and
    /// the doubles next to 1 round correctly from the 320-bit value.
    #[test]
    fn log_320_rounds_the_worst_cases_correctly() {
        for (x, want) in [
            (0x202E_A71D_85CE_E020_u64, 0xC076_0296_A66B_4300_u64),
            (0x27F9_476E_304C_D7C7, 0xC070_9B60_CAF4_7B36),
            (0x3172_6E9C_4D32_7960, 0xC064_1565_84BC_D084),
            (0x3DC6_1395_5DC8_02F8, 0xC037_F02F_9BAF_6035),
            (0x6A56_2A88_6136_29B6, 0x407D_6479_EBA7_C971),
            (0x3FF0_0000_0000_0001, 0x3CAF_FFFF_FFFF_FFFF),
            (0x3FEF_FFFF_FFFF_FFFF, 0xBCA0_0000_0000_0000),
            (0x0000_0000_0000_0001, 0xC087_4385_446D_71C3),
        ] {
            let got = log_320(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "log_320 at {x:#018X}");
        }
    }

    /// The identity log(x²) = 2·log x at x whose square is exact and whose
    /// mantissa is halved where x²'s is not (e₂ = 2e₁ − 1), so the two sides
    /// carry different multiples of ln 2: a ln 2 short by δ leaves them δ
    /// apart. At large |e| the case-(A) budget applies to both sides; near 1
    /// the two sides use different entries at both levels.
    #[test]
    fn log_320_meets_the_square_identity() {
        for x in [
            1.5 * pow2(500),
            1.5 * pow2(-500),
            1.5 * pow2(-511),
            1.4375 * pow2(300),
            1.0 + pow2(-9),
            1.0 - pow2(-10),
            1.0 + pow2(-7) - pow2(-20),
            1.0 + 3.0 * pow2(-16),
            1.0 - pow2(-8),
            0.75,
            1.375,
        ] {
            let sq = x * x;
            assert_eq!((sq / x).to_bits(), x.to_bits(), "x² exact");
            let one = log_320(x);
            let two = log_320(sq);
            let mut twice = one;
            twice.exp += 1;
            let r = rel(twice, two);
            let (e1, _, _) = reduce(x);
            let (e2, _, _) = reduce(sq);
            let bound = if e1 != 0 && e2 != 0 {
                2.0 * LOG320_TOTAL_E_NONZERO
            } else {
                2.0 * LOG320_EPS
            };
            assert!(r <= bound, "log(x²) − 2 log x: {r:e} relative at x = {x:e}");
        }
    }

    /// The second level at every boundary between its entries, through an
    /// input on each side: the index is the rounding the module doc
    /// defines, z₂ is m·rⱼ·qᵢ − 1 exactly (it sums back to the exact product
    /// at 320 bits), and |z₂| ≤ 2⁻¹⁴. The center entry has qᵢ = 1 and a zero
    /// table term.
    #[test]
    fn log_320_second_level_is_exact_and_within_its_radius() {
        let center = usize::try_from(w::LEVEL2_CENTER).expect("center");
        assert_eq!(
            w::Q2[center].to_bits(),
            1.0_f64.to_bits(),
            "q at the center"
        );
        assert!(w::NLR2_W320[center].is_zero(), "−log q at the center");
        let mut seen = [false; w::Q2.len()];
        let mut n = 0_u32;
        for &(xb, _) in &w::LOG320_REFERENCE {
            let (_, m, j) = reduce(f64::from_bits(xb));
            let i = level2_index(m, j);
            seen[i] = true;
            let z2 = level2_z(m, j, i);
            // z₂ + 1 = m·rⱼ·qᵢ, and the product at 320 bits is exact.
            let prod = Wide320::from_f64(m)
                .mul(Wide320::from_f64(t::R[j]))
                .mul(Wide320::from_f64(w::Q2[i]));
            assert!(
                z2.add(Wide320::from_f64(1.0)).sub(prod).is_zero(),
                "z2 inexact at {xb:#018X}"
            );
            assert!(
                z2.to_f64().abs() <= w::LOG320_Z2_RADIUS,
                "|z2| beyond its radius at {xb:#018X}"
            );
            n += 1;
        }
        assert!(
            seen.iter().all(|&s| s),
            "every second-level entry is reached"
        );
        assert!(n > 390, "inputs checked: {n}");
    }

    /// Next to 1 the kernel keeps full relative precision: for x within
    /// 2⁻¹⁵ of 1, rⱼ = 1 and qᵢ = 1, z₂ = x − 1, and the result is the series
    /// alone, bit for bit (every table term and e·ln 2 is exactly zero, and
    /// adding zero is exact). Against the reference values there, the error
    /// is within case (D)'s budget, the series' C/R plus Horner's rule.
    #[test]
    #[allow(
        clippy::many_single_char_names,
        reason = "x, e, m, j, i: the module doc's notation"
    )]
    fn log_320_keeps_relative_precision_next_to_one() {
        let case_d = w::LOG320_POLY_BOUND / w::LOG320_Z2_RADIUS * 1.001 + pow2(-317);
        let near = |x: f64| (x - 1.0).abs() <= pow2(-15);
        let mut n = 0_u32;
        let extra = [1.0 + pow2(-30), 1.0 - pow2(-40), 1.0 + pow2(-16) * 1.75];
        let refs = w::LOG320_REFERENCE
            .iter()
            .map(|&(xb, v)| (f64::from_bits(xb), Some(v)));
        for (x, want) in refs.chain(extra.iter().map(|&x| (x, None))) {
            if !near(x) {
                continue;
            }
            let (e, m, j) = reduce(x);
            let i = level2_index(m, j);
            assert_eq!(e, 0);
            assert_eq!(t::R[j].to_bits(), 1.0_f64.to_bits(), "r = 1 at {x:e}");
            assert_eq!(w::Q2[i].to_bits(), 1.0_f64.to_bits(), "q = 1 at {x:e}");
            let got = log_320(x);
            let series = log1p_series_320(Wide320::from_f64(x - 1.0));
            assert!(
                got.sign == series.sign && got.exp == series.exp && got.limbs == series.limbs,
                "the series alone at {x:e}"
            );
            if let Some(v) = want {
                assert!(rel(got, v) <= case_d, "near 1 at {x:e}");
                n += 1;
            }
        }
        assert!(n >= 8, "reference values next to 1: {n}");
    }
}
