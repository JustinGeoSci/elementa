// src/transcendental/logarithmic/log.rs

//! The natural logarithm `log(x) = ln x`, correctly rounded over the whole
//! domain, and the log kernel it shares with `log1p` (and, later, with the
//! inverse hyperbolic functions).
//!
//! # Method (Ziv's two steps)
//!
//! **Reduction.** A positive finite x is written x = 2ᵉ·m with m in
//! [√2/2, √2): subnormal x is first scaled by 2⁵⁴ (exact) with e lowered by
//! 54, and a mantissa at or above the double nearest √2 (which lies above
//! √2) is halved with e raised by one. m's top seven fraction bits pick one
//! of 129 table entries (`log_tables.rs`), each holding a multiplier rⱼ of
//! at most nine significant bits, and
//!
//! ```text
//! log x = e·ln 2 − log rⱼ + log1p(z),    z = m·rⱼ − 1,
//! ```
//!
//! the reduction identity (log turns products into sums; `log` itself is
//! IEEE 754-2019 Table 9.1, p. 59). The generator chose each rⱼ to
//! minimize |z| over its entry's interval and proved |z| ≤ 2⁻⁷ for every
//! entry (`LOG_Z_RADIUS`); the oracle suite re-proves it.
//!
//! **Near 1 nothing cancels.** The two entries next to m = 1, covering
//! m in [1 − 2⁻⁸, 1 + 2⁻⁷), have rⱼ = 1 and −log rⱼ = 0. For x in that
//! range e = 0, so z = x − 1 exactly (Sterbenz's lemma) and log x is the
//! series alone, with full relative precision. Everywhere else
//! |log x| ≥ 2⁻⁸: for e = 0 the entry's m lies outside that range, and
//! −log(1 − t) ≥ t and log(1 + 2⁻⁷) > 2⁻⁸; for e ≠ 0, |log x| ≥
//! |e|·ln 2 − ln 2/2 ≥ |e|·ln 2/2.
//!
//! **Fast path.** z is formed exactly as a double-double: `two_product(m,
//! rⱼ)` is exact, the high part minus 1 is exact by Sterbenz's lemma
//! (the product lies within 2⁻⁷ of 1), and the low part rides along. The
//! series log1p(z) = z − z²/2 + z³/3 + z⁴·(−1/4 + z/5 − ⋯ − z⁶/10) is
//! summed with its first three terms in double-double and the tail in
//! doubles; e·ln 2 uses ln 2 split so that e·`LN2_HI` is exact for every
//! |e| ≤ 1076; −log rⱼ is a double-double table entry. Ziv's test with
//! ε = 2⁻⁶³ decides. Results are never subnormal: the smallest nonzero
//! |log x| is about 2⁻⁵³, at the doubles next to 1.
//!
//! **Accurate path.** The same reduction in the 192-bit number
//! ([`Wide`]): z = m·rⱼ − 1 is exact (a 53-bit significand times a
//! 9-bit one), −log rⱼ comes from a 192-bit table, ln 2 is held to about
//! 384 bits as two words, and log1p(z) is its Taylor series to degree 26.
//! The result is within 2⁻¹⁶⁷ and is rounded once.
//!
//! # Correct rounding
//!
//! The fast path's bound is rigorous and its test is exact, so an accepted
//! result is correctly rounded. The accurate path is within 2⁻¹⁶⁷ relative
//! of log x. Lefèvre and Muller found the worst cases for all double
//! inputs (2003, §4 and Table 5, pp. 13 and 15): no log x has more than 64
//! identical bits after the rounding bit (their Property 2, p. 13: 2⁻¹¹⁸
//! suffices), so log x is more than 2⁻¹¹⁸ relative from every rounding
//! breakpoint and the single rounding is correct. `log` has no gaps; its
//! only exact case is log 1 = 0, handled first.
//!
//! The bounds are sums of named terms in the "Error budgets" section below,
//! each checked at compile time against its stated total. The polynomial terms
//! are the machine-checked claims `log_fast` (`LOG_FAST_POLY_BOUND`) and
//! `log_accurate` (`LOG_ACCURATE_POLY_BOUND`), both proven by the bound
//! checker's series route, which bounds the error majorant Σ |aₖ|·Rᵏ; every
//! power in it is at least 1 (the constant coefficient is exactly 0), so a
//! claim C over |z| ≤ R also gives |E(z)| ≤ C·|z|/R.
//!
//! # Special values
//!
//! `log(NaN)` and `log(x)` for x < 0, −∞ included, are the canonical NaN;
//! `log(±0) = −∞`; `log(+∞) = +∞`; `log(1) = +0`.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::cast_possible_wrap,
    reason = "every cast is the reduction's integer bookkeeping: the raw \
              exponent field is in 0..2048, e is in ±1077, the table index \
              is in 0..129, and |e| fits a u64; each bound is in the rustdoc"
)]

use super::log_pow_tables as pt;
use super::log_tables as t;
use crate::arith::dd::Dd;
use crate::arith::eft::two_product;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};

/// The fraction bits of a double.
const FRAC_MASK: u64 = 0x000F_FFFF_FFFF_FFFF;

/// 2⁵⁴, for scaling subnormal inputs into the normal range.
const TWO54: f64 = f64::from_bits((1023_u64 + 54) << 52);

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms, each a rigorous bound derived in its
// doc comment. The polynomial terms are the machine-checked claims in
// `log_tables.rs`. Every stated total has a named compile-time check (named
// rather than `const _`, so Rust 1.88's dead-code pass sees the terms used).

/// The fast polynomial's truncation, relative to log x. Near 1 (e = 0,
/// rⱼ = 1) log x = log1p(z), and |E(z)| ≤ C·|z|/R with R = 2⁻⁷, while
/// |log1p(z)| ≥ |z|/(1 + |z|) ≥ |z|·(1 − 2⁻⁷): at most (C/R)·(1 + 2⁻⁶).
/// Elsewhere |log x| ≥ 2⁻⁸ and |E| ≤ C: at most 2⁸·C. The larger governs.
const LOG_FAST_POLY: f64 = {
    let near1 = t::LOG_FAST_POLY_BOUND / t::LOG_Z_RADIUS * (1.0 + neg_pow2(6));
    let other = t::LOG_FAST_POLY_BOUND * 256.0;
    if near1 > other { near1 } else { other }
};

/// The series tail −1/4 + z/5 − ⋯ − z⁶/10, evaluated in doubles from z's high
/// part by Estrin's scheme: (c₀ + zₕc₁) + zₕ²(c₂ + zₕc₃), plus zₕ⁴ times
/// (c₄ + zₕc₅) + zₕ²c₆. Each rounding errs by at most u = 2⁻⁵³ of its value
/// and reaches the tail scaled by the power of zₕ it is later multiplied by.
/// Three additions reach it unscaled (forming c₀ + zₕc₁, the low half, and
/// the tail), each of a value below 0.26: at most 0.78u. Every other
/// rounding is scaled by at least |zₕ| ≤ 2⁻⁷ or is a product of size below
/// 2⁻⁷·0.26: under 0.02u in all. So the evaluation errs by under 0.8u <
/// 2⁻⁵³·³; dropping z's low part (at most u·|z|) moves the tail by under its
/// derivative 0.21 times that, under 2⁻⁶². The tail multiplies z⁴, so the
/// term is off by under |z|⁴·2⁻⁵³·²: relative to log1p(z) near 1, under
/// |z|³·2⁻⁵³·¹ ≤ 2⁻⁷⁴·¹; elsewhere, against |log x| ≥ 2⁻⁸, under
/// 2⁻²⁸·2⁻⁵³·²·2⁸ = 2⁻⁷³·². (The coefficients' own roundings are inside the
/// polynomial's claim.) A Horner evaluation of the same tail is bounded the
/// same way, by the same weighted count.
const LOG_FAST_TAIL: f64 = neg_pow2(72);

/// The term z⁴·tail, formed in doubles from z²'s head (see
/// [`log1p_series_dd`]). z²'s head is z² within (1 + 8u)·u relative (the
/// double-double square errs by 7u² and its low word is at most u of the
/// head), so its square is z⁴ within 2.01u; the two products round once
/// each, so the term is off by at most 4.01u of itself, the computed tail
/// taken as given (its own error is `LOG_FAST_TAIL`). |tail| < 0.26 (the
/// series' terms after −1/4 are below 2⁻⁹). Near 1, against
/// |log1p(z)| ≥ |z|·(1 − 2⁻⁷): at most 4.01u·|z|³·0.26·(1 + 2⁻⁶) ≤ 2⁻⁷³·⁹
/// for |z| ≤ 2⁻⁷. Elsewhere the term is below 2⁻²⁸·0.26 and its error below
/// 2⁻⁸⁰·⁹⁴ absolute, against |log x| ≥ 2⁻⁸: under 2⁻⁷²·⁹⁴. Bounded by
/// 2⁻⁷².
const LOG_FAST_Z4: f64 = neg_pow2(72);

/// The double-double operations. In the series, two additions each err
/// by at most 4u²·(|a| + |b|), and |a| + |b| ≤ 1.02·|log1p(z)|, and the
/// addition of the double z⁴·tail by at most 2u² of the same; the
/// products forming z², z³, and z³/3 err by at most 7u² of terms below
/// 2⁻⁶ of the result: under 15u². The two outer additions err by at most
/// 4u² times the sum of their operands' magnitudes, which is at most 5
/// times |log x| (e = 0, rⱼ ≠ 1: |−log rⱼ| + |log1p z| ≤ |log m| +
/// 2|log1p z| ≤ |log m|·(1 + 2·2⁻⁶·⁹⁹/2⁻⁸) < 5|log m|; e ≠ 0: (|e| ln 2 +
/// 0.37)/(|e| ln 2 − 0.35) < 3.1): under 40u². In all, under 55u² < 2⁻¹⁰⁰,
/// bounded by 2⁻⁹⁸.
const LOG_FAST_DD: f64 = neg_pow2(98);

/// The table entry −log rⱼ as a double-double: within 2⁻¹⁰⁶ of its value,
/// which is below 0.36, so under 2⁻¹⁰⁷·⁵ absolute; against |log x| ≥ 2⁻⁸
/// (rⱼ ≠ 1 implies the "elsewhere" case), under 2⁻⁹⁹·⁵. Bounded by 2⁻⁹⁸.
const LOG_FAST_TABLE: f64 = neg_pow2(98);

/// e·ln 2. e·`LN2_HI` is exact (42 significant bits times |e| < 2¹¹);
/// e·`LN2_LO` rounds by at most 2⁻⁵³ of itself, and `LN2_HI` + `LN2_LO` is
/// within 2⁻⁵³·|`LN2_LO`| of ln 2, with |`LN2_LO`| < 2⁻⁴². The error is under
/// |e|·2⁻⁹⁴, and |log x| ≥ |e|·ln 2/2 > |e|·2⁻¹·⁵³: under 2⁻⁹²·⁴ relative.
const LOG_FAST_LN2: f64 = neg_pow2(92);

/// The fast kernel's relative error: the sum of its terms. The reduction
/// itself (the scaling, the halving, z) is exact. `log1p` builds on this
/// figure, so it is exported.
pub(in crate::transcendental) const LOG_FAST_TOTAL: f64 =
    LOG_FAST_POLY + LOG_FAST_TAIL + LOG_FAST_Z4 + LOG_FAST_DD + LOG_FAST_TABLE + LOG_FAST_LN2;

/// The fast path's stated relative bound, the ε the rounding test uses.
const LOG_FAST_REL: f64 = neg_pow2(63);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const LOG_FAST_BUDGET_HOLDS: () = assert!(LOG_FAST_TOTAL * SUM_SLACK <= LOG_FAST_REL);

/// z's truncation in the accurate kernel. For a double input (`log`), m has
/// 53 significant bits and rⱼ at most nine, so m·rⱼ is exact and so is z.
/// For a 192-bit input (`log1p`'s 1 + x), the product is truncated by at most
/// 2⁻¹⁹¹ of itself (at most 1 + 2⁻⁷), which moves log1p(z) by under
/// 2⁻¹⁹⁰·⁹·(1 + 2⁻⁶); with rⱼ = 1 the product is exact, so this arises only
/// where |log u| ≥ 2⁻⁸: under 2⁻¹⁸²·⁸ relative. Bounded by 2⁻¹⁸².
const LOG_ACC_Z: f64 = neg_pow2(182);

/// The degree-26 series' truncation, relative, exactly as for the fast
/// polynomial: the larger of (C/R)·(1 + 2⁻⁶) and 2⁸·C.
const LOG_ACC_POLY: f64 = {
    let near1 = t::LOG_ACCURATE_POLY_BOUND / t::LOG_Z_RADIUS * (1.0 + neg_pow2(6));
    let other = t::LOG_ACCURATE_POLY_BOUND * 256.0;
    if near1 > other { near1 } else { other }
};

/// Horner's rule over 26 steps: each multiplication truncates by at most
/// 2⁻¹⁹¹ of |acc·z| < 0.01 and each addition by 2⁻¹⁹¹ of |acc| < 1.01, and
/// errors are later multiplied only by powers of z: under 26·1.02·2⁻¹⁹¹ <
/// 2⁻¹⁸⁶·²⁷ absolute on acc ≥ 0.99, and the final product by z adds 2⁻¹⁹¹:
/// under 2⁻¹⁸⁶·² relative to log1p(z), so under 2⁻¹⁸⁵·² relative to log x on
/// every branch (elsewhere |log1p z| ≤ 2⁻⁶·⁹⁹ against |log x| ≥ 2⁻⁸).
const LOG_ACC_HORNER: f64 = neg_pow2(185);

/// −log rⱼ at 192 bits, rounded to nearest: within 2⁻¹⁹² of its value
/// (below 0.36), so under 2⁻¹⁹³·⁵ absolute, under 2⁻¹⁸⁵·⁵ against
/// |log x| ≥ 2⁻⁸.
const LOG_ACC_TABLE: f64 = neg_pow2(185);

/// e·ln 2 in the 192-bit number: the product |e|·(ln 2)_hi truncates by at
/// most 2⁻¹⁹¹ of itself, the low word's product and the split of ln 2 add
/// under 2⁻³⁷⁰·|e|, and |log x| ≥ |e|·ln 2/2: under 2⁻¹⁹⁰ relative.
const LOG_ACC_LN2: f64 = neg_pow2(189);

/// The two outer additions, each truncating by at most 2⁻¹⁹¹ of its result,
/// whose operands' magnitudes sum to at most 5·|log x| (as for the fast
/// path): under 2·5·2⁻¹⁹¹ < 2⁻¹⁸⁷·⁶.
const LOG_ACC_SUM: f64 = neg_pow2(187);

/// The accurate kernel's relative error before its one rounding. `log1p`'s
/// accurate path builds on this figure, so it is exported.
pub(in crate::transcendental) const LOG_ACCURATE_TOTAL: f64 =
    LOG_ACC_Z + LOG_ACC_POLY + LOG_ACC_HORNER + LOG_ACC_TABLE + LOG_ACC_LN2 + LOG_ACC_SUM;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const LOG_ACCURATE_BUDGET_HOLDS: () = assert!(LOG_ACCURATE_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for `log`: its largest run is 64 identical bits
/// (Lefèvre–Muller 2003, Property 2), which needs the value within
/// 2^−(54 + 64 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const LOG_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 64 + 1));

// ===========================================================================
// The function
// ===========================================================================

/// The natural logarithm.
#[doc(alias = "ln")]
#[must_use]
pub const fn log(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if abs == 0 {
        return f64::NEG_INFINITY; // log(±0) = −∞
    }
    if bits >> 63 == 1 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // x < 0, −∞ included
    }
    if abs == 0x7FF0_0000_0000_0000 {
        return f64::INFINITY;
    }
    if bits == 0x3FF0_0000_0000_0000 {
        return 0.0; // log 1 = +0, the one exact case
    }
    if let Some(r) = round_dd(log_kernel_dd(x), LOG_FAST_REL) {
        return r;
    }
    log_kernel_wide(Wide::from_f64(x)).to_f64()
}

// ===========================================================================
// The shared kernel
// ===========================================================================

/// The reduction of a positive finite double: (e, m, j) with x = 2ᵉ·m,
/// m in [√2/2, √2) as a double (exact), and j the table index. A subnormal x
/// is scaled by 2⁵⁴ first (exact), so the exponent field is never 0 below.
#[inline]
pub(in crate::transcendental) const fn reduce(x: f64) -> (i32, f64, usize) {
    let mut b = x.to_bits();
    let mut e: i32 = 0;
    if b >> 52 == 0 {
        b = (x * TWO54).to_bits();
        e = -54;
    }
    let field = ((b >> 52) & 0x7FF) as i32;
    let frac = b & FRAC_MASK;
    let top7 = (frac >> 45) as usize;
    if frac >= t::SQRT2_FRAC {
        // The mantissa is at or above the double nearest √2: halve it. Then
        // top7 ≥ 53, the first index the lower half uses.
        let m = f64::from_bits(frac | (1022_u64 << 52));
        (e + field - 1022, m, top7 - t::LOWER_FIRST)
    } else {
        let m = f64::from_bits(frac | (1023_u64 << 52));
        (e + field - 1023, m, t::N_LOWER + top7)
    }
}

/// z = m·rⱼ − 1 exactly, as a double-double: the product is exact as
/// (p, pe) by `two_product`, and p − 1 is exact by Sterbenz's lemma because
/// p lies within 2⁻⁷ of 1 (so in [1/2, 2]); pe rides along as the low part.
#[inline]
pub(in crate::transcendental) const fn reduced_z(m: f64, j: usize) -> Dd {
    let (p, pe) = two_product(m, t::R[j]);
    Dd::from_sum(p - 1.0, pe)
}

/// The shared parts of log x for a positive finite double: the exponent e
/// of the reduction x = 2ᵉ·m, the table term −log rⱼ, and the series
/// log1p(z) on the exact z = m·rⱼ − 1, each within the bounds the module
/// doc derives. The two mantissa terms are returned **separately** so that
/// every caller combines them in its own proven order of operations:
/// [`log_kernel_dd`] adds e·ln 2 first, exactly as it did before this
/// extraction, so `log`, `log1p`, `asinh`, and `atanh` return the same
/// bits; `log10` instead sums the two terms and multiplies by log₁₀e,
/// under its own budget.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc's notation"
)]
pub(in crate::transcendental) const fn log_parts_dd(x: f64) -> (i32, Dd, Dd) {
    let (e, m, j) = reduce(x);
    let series = log1p_series_dd(reduced_z(m, j));
    let (th, tl) = t::NEG_LOG_R_DD[j];
    (e, Dd { hi: th, lo: tl }, series)
}

/// log x for a positive finite double, as a double-double within
/// `LOG_FAST_TOTAL` relative (see the module doc and the budgets).
#[inline]
pub(in crate::transcendental) const fn log_kernel_dd(x: f64) -> Dd {
    let (e, nlr, series) = log_parts_dd(x);
    let ef = e as f64; // |e| ≤ 1077, exact
    // e·LN2_HI is exact; from_sum keeps the pair exact.
    let eln2 = Dd::from_sum(ef * t::LN2_HI, ef * t::LN2_LO);
    eln2.add(nlr).add(series)
}

/// log1p(z) for |z| ≤ 2⁻⁷ as a double-double: z − z²/2 + z³/3 in
/// double-double, plus z⁴ times the tail −1/4 + z/5 − ⋯ − z⁶/10, both the
/// tail and the product z⁴·tail in doubles (`LOG_FAST_Z4`).
/// This is exactly the polynomial that the machine-checked claims
/// `LOG_FAST_POLY_BOUND` and `LOG1P_SMALL_POLY_BOUND` are proven for.
#[inline]
pub(in crate::transcendental) const fn log1p_series_dd(z: Dd) -> Dd {
    let zh = z.hi;
    let c = &t::LOG1P_FAST_TAIL;
    // Estrin's scheme: the same polynomial, a shorter dependency chain.
    let z2h = zh * zh;
    let z4h = z2h * z2h;
    let lo = (c[0] + zh * c[1]) + z2h * (c[2] + zh * c[3]);
    let hi = (c[4] + zh * c[5]) + z2h * c[6];
    let tail = lo + z4h * hi;
    let z2 = z.mul(z);
    let z3 = z2.mul(z);
    let third = Dd {
        hi: t::THIRD_HI,
        lo: t::THIRD_LO,
    };
    // z⁴·tail is below 2⁻²⁹·⁹ in magnitude, so it is formed in doubles from
    // z²'s head (`LOG_FAST_Z4`).
    let z4_tail = (z2.hi * z2.hi) * tail;
    z.add(z2.scale(-0.5)) // exact scaling
        .add(z3.mul(third))
        .add_f64(z4_tail)
}

/// The shared parts of log u for a positive 192-bit u, before any
/// combination: the exponent e, the 192-bit table term −log rⱼ, and the
/// degree-26 series on z. As with [`log_parts_dd`], the two mantissa terms
/// stay separate so each caller keeps its own order of operations;
/// [`log_kernel_wide`] rebuilds exactly the expression it built before
/// this extraction. u's top 53 bits choose the table entry exactly as
/// `reduce` does for a double, so the reduced m lies in [s/2, s), s the
/// double nearest √2, and within the interval of its entry: the same
/// closed intervals the generator and the oracle suite bound z over.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc's notation"
)]
pub(in crate::transcendental) const fn log_parts_wide(u: Wide) -> (i32, Wide, Wide) {
    // u = M·2^exp with M in [1, 2); the 52 bits after the leading one.
    let frac = (u.limbs[0] >> 11) & FRAC_MASK;
    let top7 = (frac >> 45) as usize;
    let (e, m_exp, j) = if frac >= t::SQRT2_FRAC {
        (u.exp + 1, -1, top7 - t::LOWER_FIRST)
    } else {
        (u.exp, 0, t::N_LOWER + top7)
    };
    let m = Wide {
        sign: false,
        limbs: u.limbs,
        exp: m_exp,
    };
    let z = m.mul(Wide::from_f64(t::R[j])).sub(Wide::from_f64(1.0));
    (e, t::NEG_LOG_R_WIDE[j], log1p_series_wide(z))
}

/// log u for a positive 192-bit u, before rounding, within
/// `LOG_ACCURATE_TOTAL` relative.
#[inline]
pub(in crate::transcendental) const fn log_kernel_wide(u: Wide) -> Wide {
    let (e, nlr, series) = log_parts_wide(u);
    let kabs = e.unsigned_abs() as u64;
    let hi = t::LN2_WIDE_HI.mul_u64(kabs);
    let lo = t::LN2_WIDE_LO.mul_u64(kabs);
    let eln2 = if e < 0 { hi.add(lo).neg() } else { hi.add(lo) };
    eln2.add(nlr).add(series)
}

/// log1p(z) for |z| ≤ 2⁻⁷ in the 192-bit number: Σ (−1)^(k+1) zᵏ/k to degree
/// 26 by Horner's rule (the polynomial of `LOG_ACCURATE_POLY_BOUND`).
#[inline]
pub(in crate::transcendental) const fn log1p_series_wide(z: Wide) -> Wide {
    let mut acc = t::LOG1P_WIDE[26];
    let mut i = 26;
    while i > 1 {
        i -= 1;
        acc = acc.mul(z).add(t::LOG1P_WIDE[i]);
    }
    acc.mul(z)
}

// ===========================================================================
// The fast log for pow
// ===========================================================================
//
// pow's fast path forms y·L from a double-double L ≈ ln x and passes it to
// exp. An error ε_L relative to ln x becomes an absolute error |y·ln x|·ε_L
// in the exponent, the same relative error in the result, and |y·ln x| <
// 746 < 2⁹·⁵⁴ wherever the result is finite and nonzero. Giving the log a
// quarter of pow's 2⁻⁶³ needs ε_L ≤ 2⁻⁷⁵ relative to ln x for every positive
// finite x. `log_kernel_dd` is proven to about 2⁻⁷¹ (its tail term alone is
// 2⁻⁷²), so pow has a kernel of its own: the same reduction and table, with
// one more series term in double-double, so that the first term left in
// doubles is z⁵/5 rather than z⁴/4.

/// pow's fast-log polynomial truncation, relative to log x, exactly as for
/// the fast polynomial: the claim C = `LOG_POW_FAST_POLY_BOUND` (2⁻⁸⁶ over
/// |z| ≤ 2⁻⁷) gives the larger of (C/R)·(1 + 2⁻⁶) near 1 and 2⁸·C elsewhere.
const LOG_POW_POLY: f64 = {
    let near1 = pt::LOG_POW_FAST_POLY_BOUND / t::LOG_Z_RADIUS * (1.0 + neg_pow2(6));
    let other = pt::LOG_POW_FAST_POLY_BOUND * 256.0;
    if near1 > other { near1 } else { other }
};

/// The series past z⁴, z⁵·T(z) with T = c₅ + z·c₆ + ⋯ + z⁶·c₁₁, evaluated
/// in doubles: T(zₕ) by Horner's rule, then w = zₕ·T, then z⁴·w in
/// double-double.
/// - Horner's rule: the last addition c₅ + zₕ·(…) errs by at most u = 2⁻⁵³
///   of its value, below 0.2014 (|c₅| = 0.2 and the rest is below
///   2⁻⁷·0.17); every earlier rounding reaches T scaled by at least
///   |zₕ| ≤ 2⁻⁷ and is of a value below 0.17: under 0.003u in all. So T is
///   off by under 0.205u, and |T| ≥ 0.2 − 2⁻⁷·0.17 > 0.198: under 1.04u
///   relative.
/// - Using zₕ for z (|z − zₕ| ≤ u·|z|) moves zₕ·T by under u relative (T's
///   own change is under its derivative 0.17 times u·|z|, far below);
///   the product zₕ·T rounds by under u. So w is within 3.05u of z·T.
/// - z⁴·w as a double-double times a double errs by under 7u² relative.
///
/// The term is off by under 3.06u·|z⁵·T| ≤ 0.62u·|z|⁵. Near 1 (e = 0,
/// rⱼ = 1), against |log1p(z)| ≥ |z|·(1 − 2⁻⁷): under 0.63u·|z|⁴ ≤
/// 0.63·2⁻⁸¹ < 2⁻⁸¹·⁶. Elsewhere, against |log x| ≥ 2⁻⁸: under
/// 0.62u·2⁻³⁵·2⁸ < 2⁻⁸⁰·⁶. Bounded by 2⁻⁸⁰. (With three double-double
/// terms, the term left in doubles would be z⁴·(−1/4 + ⋯): under
/// 0.77u·2⁻²⁸·2⁸ ≈ 2⁻⁷³·⁴ elsewhere, more than 2⁻⁷⁵ on its own, so four
/// is the fewest that meets the requirement.)
const LOG_POW_TAIL: f64 = neg_pow2(80);

/// The double-double operations, as for `LOG_FAST_DD` with one more term.
/// In the series, four additions each err by at most 4u²·(|a| + |b|), with
/// |a| + |b| ≤ 1.02·|log1p(z)|: under 16.4u². The products forming z², z³,
/// z⁴ and z³/3 err by at most 7u² of terms below 2⁻⁶ of the result (z⁴/4
/// is an exact scaling): under 15u². The two outer additions err by at
/// most 4u² times the sum of their operands' magnitudes, at most 5 times
/// |log x|: under 40u². In all, under 72u² < 2⁻⁹⁹·⁸, bounded by 2⁻⁹⁸.
const LOG_POW_DD: f64 = neg_pow2(98);

/// The fast log for pow's relative error, relative to ln x for every
/// positive finite x, subnormals included: the polynomial, the tail, the
/// double-double operations, and the table and ln 2 terms of the fast
/// kernel, which this kernel shares unchanged (`LOG_FAST_TABLE`,
/// `LOG_FAST_LN2`). The reduction is exact.
pub(in crate::transcendental) const LOG_POW_EPS: f64 =
    LOG_POW_POLY + LOG_POW_TAIL + LOG_POW_DD + LOG_FAST_TABLE + LOG_FAST_LN2;

/// The requirement pow's fast path places on its log: 2⁻⁷⁵ relative.
const LOG_POW_REQUIRED: f64 = neg_pow2(75);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const LOG_POW_BUDGET_HOLDS: () = assert!(LOG_POW_EPS * SUM_SLACK <= LOG_POW_REQUIRED);

/// ln x for a positive finite double, as a double-double within
/// `LOG_POW_EPS` (under 2⁻⁷⁷·⁶) relative, for pow and powr. The reduction,
/// the table −log rⱼ and the combination with e·ln 2 are `log_kernel_dd`'s,
/// in the same order; only the series differs (see
/// [`log1p_series_pow_dd`]). Its polynomial is the machine-checked claim
/// `log_pow_fast`. x = 1 gives exactly 0: e = 0, rⱼ = 1 and z = 0.
#[inline]
pub(in crate::transcendental) const fn log_pow_dd(x: f64) -> Dd {
    let (e, m, j) = reduce(x);
    let series = log1p_series_pow_dd(reduced_z(m, j));
    let nlr = Dd {
        hi: t::NEG_LOG_R_DD[j].0,
        lo: t::NEG_LOG_R_DD[j].1,
    };
    let ef = e as f64; // |e| ≤ 1077, exact
    // e·LN2_HI is exact (the product LN2_LO·e is the same rounding as
    // e·LN2_LO); from_sum keeps the pair exact.
    let eln2 = Dd::from_sum(ef * t::LN2_HI, t::LN2_LO * ef);
    eln2.add(nlr).add(series)
}

/// log1p(z) for |z| ≤ 2⁻⁷ as a double-double: z − z²/2 + z³/3 − z⁴/4 in
/// double-double, plus z⁴·(zₕ·T(zₕ)) with T = c₅ + zₕc₆ + ⋯ + zₕ⁶c₁₁ in
/// doubles by Horner's rule: the polynomial of the claim `log_pow_fast`.
#[inline]
const fn log1p_series_pow_dd(z: Dd) -> Dd {
    let zh = z.hi;
    let c = &pt::LOG_POW_TAIL;
    let mut tail = c[6];
    let mut i = 6;
    while i > 0 {
        i -= 1;
        tail = c[i] + zh * tail;
    }
    let z2 = z.mul(z);
    let z3 = z2.mul(z);
    let z4 = z2.mul(z2);
    let third = Dd {
        hi: t::THIRD_HI,
        lo: t::THIRD_LO,
    };
    z.add(z2.scale(-0.5)) // exact scaling
        .add(z3.mul(third))
        .add(z4.scale(-0.25)) // exact scaling
        .add(z4.mul_f64(zh * tail))
}

#[cfg(test)]
mod tests {
    use super::{
        LOG_FAST_REL, LOG_FAST_TOTAL, LOG_POW_EPS, log_kernel_dd, log_kernel_wide, log_pow_dd,
        reduce, reduced_z,
    };
    use crate::arith::dd::Dd;
    use crate::arith::eft::{two_product, two_sum};
    use crate::arith::wide::Wide;
    use crate::arith::ziv::round_dd;
    use crate::transcendental::logarithmic::log_tables as t;

    /// 2^k as a double, for |k| ≤ 1022.
    fn pow2(k: i32) -> f64 {
        f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
    }

    /// The table entry whose interval holds the mantissa m in [s/2, s).
    fn expected_index(m: f64) -> usize {
        let b = m.to_bits();
        let top7 = usize::try_from((b >> 45) & 0x7F).expect("seven bits");
        if m < 1.0 {
            top7 - t::LOWER_FIRST
        } else {
            t::N_LOWER + top7
        }
    }

    /// The reduction at every boundary between table entries, at the halving
    /// point, and at the ends of the rⱼ = 1 region, each with its two
    /// neighboring doubles, in three binades (one subnormal, so the 2⁵⁴
    /// scaling is exercised; there only the m a subnormal can hold exactly). For each: the index is the entry whose
    /// interval holds m, x = 2ᵉ·m exactly, the product m·rⱼ is exact as a
    /// pair, its high part minus 1 is exact (Sterbenz), the kernel's z is that
    /// exact difference as a normalized pair, and |z| ≤ 2⁻⁷.
    #[test]
    #[allow(
        clippy::many_single_char_names,
        reason = "the names follow the module doc's notation"
    )]
    fn log_reduction_holds_at_every_table_boundary() {
        let s = f64::from_bits(0x3FF0_0000_0000_0000 | t::SQRT2_FRAC);
        let check = |m: f64| {
            if m < s / 2.0 || m >= s {
                return 0_u32;
            }
            for scale in [-1023, 0, 1000] {
                let x = m * pow2(scale.max(-1022)) * pow2((scale + 1022).min(0));
                if scale == -1023 && (x * pow2(1022) * 2.0).to_bits() != m.to_bits() {
                    continue; // m·2⁻¹⁰²³ is not a double
                }
                let (e, rm, j) = reduce(x);
                assert_eq!(rm.to_bits(), m.to_bits(), "m at {x:e}");
                assert_eq!(e, scale, "e at {x:e}");
                assert_eq!(j, expected_index(m), "index at {x:e}");
                // The kernel's z against the exact product (p, pe): p − 1 is
                // exact, and z is the normalized pair of (p − 1) + pe, so it
                // is m·rⱼ − 1 exactly.
                let (p, pe) = two_product(rm, t::R[j]);
                assert_eq!(
                    ((p - 1.0) + 1.0).to_bits(),
                    p.to_bits(),
                    "p − 1 inexact at {x:e}"
                );
                let z = reduced_z(rm, j);
                let (sh, sl) = two_sum(p - 1.0, pe);
                assert_eq!(
                    (z.hi.to_bits(), z.lo.to_bits()),
                    (sh.to_bits(), sl.to_bits()),
                    "z at {x:e}"
                );
                let zz = z.hi + z.lo;
                assert!(
                    zz.abs() <= t::LOG_Z_RADIUS,
                    "|z| = {zz:e} exceeds the radius at {x:e}"
                );
            }
            1
        };
        let around = |m: f64| {
            let b = m.to_bits();
            check(f64::from_bits(b - 1)) + check(m) + check(f64::from_bits(b + 1))
        };
        let mut n = around(s) + around(s / 2.0) + around(1.0);
        for k in 0..128_u32 {
            let step = f64::from(k) / 128.0;
            n += around(1.0 + step) + around(0.5 * (1.0 + step));
        }
        assert!(n > 380, "boundaries enumerated: {n}");
    }

    /// The published worst cases (Lefèvre–Muller 2003, Table 5, p. 15) and
    /// further hard cases from the published data, evaluated **through the
    /// accurate path alone**, so the 192-bit kernel is exercised even where
    /// the fast path would have answered.
    #[test]
    fn log_accurate_path_alone_decides_the_worst_cases() {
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
            let got = log_kernel_wide(Wide::from_f64(f64::from_bits(x)))
                .to_f64()
                .to_bits();
            assert_eq!(got, want, "accurate path at {x:#018X}");
        }
    }

    /// The accurate kernel against the identity log(x²) = 2·log x, at x
    /// whose square is exact and whose exponents do not simply double (x's
    /// mantissa is halved and x²'s is not, so e₂ = 2e₁ − 1). A ln 2 held to
    /// 128 bits, off by δ ≈ 2⁻¹²⁹, then leaves the two sides δ apart,
    /// about 2⁻¹³⁸ relative at |log x²| near 700: far above the 2⁻¹⁷⁸
    /// asked here. With the full constant each side is within the kernel's
    /// 2⁻¹⁸⁰ budget. The near-1 inputs check the series itself the same way:
    /// x² lies in a different entry from x, so a short series or a wrong
    /// table entry shows. At x = 1 + 2⁻⁷ − 2⁻²⁰, |z| is nearly the radius and
    /// log x ≈ z, so dropping the series' last two terms leaves an error near
    /// z²⁵/25 ≈ 2⁻¹⁷⁹·⁶, about 2⁻¹⁷²·⁶ relative: well above 2⁻¹⁷⁸.
    #[test]
    fn log_accurate_kernel_meets_the_square_identity() {
        for x in [
            1.5 * pow2(500),
            1.5 * pow2(-500),
            1.5 * pow2(-511),
            1.4375 * pow2(300),
            1.0 + pow2(-9),
            1.0 - pow2(-10),
            1.0 + pow2(-7) - pow2(-20),
            1.0 - pow2(-8),
            1.0 + 3.0 * pow2(-8),
            0.75,
            1.375,
        ] {
            let sq = x * x;
            assert_eq!((sq / x).to_bits(), x.to_bits(), "x² exact");
            let one = log_kernel_wide(Wide::from_f64(x));
            let two = log_kernel_wide(Wide::from_f64(sq));
            let mut twice = one;
            twice.exp += 1;
            let d = two.sub(twice).to_f64().abs();
            let v = two.to_f64().abs();
            assert!(
                d <= v * pow2(-178),
                "log(x²) − 2 log x = {d:e} at x = {x:e} (log x² = {v:e})"
            );
        }
    }

    /// How often the fast path declines on a seeded sample log-uniform over
    /// the whole domain. The sample is fixed, so the fraction is a measured
    /// constant of the build; the assert is a loose ceiling that catches a
    /// fast path that has stopped accepting. The measured per-band
    /// fractions are recorded in the step's installation document.
    #[test]
    fn log_fast_path_fraction_stays_small() {
        let mut state = 0x5EED_0000_0000_0002_u64;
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
            if round_dd(log_kernel_dd(x), LOG_FAST_REL).is_none() {
                declined += 1;
            }
        }
        assert!(
            declined * 16 < total,
            "the fast path declined {declined} of {total}"
        );
    }

    /// |L − ln x| / |ln x| for a double-double L, against the 192-bit
    /// kernel (within 2⁻¹⁶⁷ of ln x, far below the bounds checked here).
    fn pow_log_error(l: Dd, x: f64) -> f64 {
        let want = log_kernel_wide(Wide::from_f64(x));
        let got = Wide::from_f64(l.hi).add(Wide::from_f64(l.lo));
        (got.sub(want).to_f64() / want.to_f64()).abs()
    }

    /// pow's fast log within `LOG_POW_EPS` of ln x: at the doubles next to
    /// every table boundary, where |z| is largest (near 2⁻⁷ above m = 1, the
    /// worst case for the terms left in doubles), in binades from the
    /// subnormal range (through the 2⁵⁴ scaling) to the top, so that |e| is
    /// large; on dense runs of doubles where z is near 2⁻⁷ and near −2⁻⁸
    /// with e = 0; and next to 1. ln 1 is exactly 0.
    #[test]
    fn log_pow_dd_meets_its_bound() {
        let one = log_pow_dd(1.0);
        assert!(one.hi == 0.0 && one.lo == 0.0, "ln 1 = 0 exactly");
        let s = f64::from_bits(0x3FF0_0000_0000_0000 | t::SQRT2_FRAC);
        let mut worst = 0.0_f64;
        let mut n = 0_u32;
        let mut check = |x: f64| {
            let r = pow_log_error(log_pow_dd(x), x);
            assert!(r <= LOG_POW_EPS, "log_pow_dd({x:e}) off by {r:e}");
            worst = worst.max(r);
            n += 1;
        };
        for k in 0..128_u32 {
            let step = f64::from(k) / 128.0;
            for b in [1.0 + step, 0.5 * (1.0 + step)] {
                if b < s / 2.0 || b >= s {
                    continue;
                }
                for m in [
                    f64::from_bits(b.to_bits() - 1),
                    f64::from_bits(b.to_bits() + 1),
                ] {
                    if m < s / 2.0 || m >= s {
                        continue;
                    }
                    for scale in [0, 1, -1, 700, -700, 1000] {
                        check(m * pow2(scale));
                    }
                    // Subnormal: m·2⁻¹⁰³⁰, rounded to the subnormal grid.
                    check(m * pow2(-1000) * pow2(-30));
                }
            }
        }
        for i in 0..4096_u64 {
            check(f64::from_bits((1.0 + pow2(-7)).to_bits() - 1 - i));
            check(f64::from_bits((1.0 - pow2(-8)).to_bits() + i));
        }
        for x in [
            f64::from_bits(0x3FF0_0000_0000_0001),
            f64::from_bits(0x3FEF_FFFF_FFFF_FFFF),
            1.0 + pow2(-30),
            1.0 - pow2(-20),
            f64::MIN_POSITIVE,
            f64::from_bits(0x000F_FFFF_FFFF_FFFF),
            f64::from_bits(1),
            f64::MAX,
            s,
            f64::from_bits(s.to_bits() - 1),
        ] {
            check(x);
        }
        assert!(n > 9000 && worst > 0.0, "inputs checked: {n}");
    }

    /// pow's fast log against `log_kernel_dd`, which combines
    /// `log_parts_dd`'s terms in the same order: the two differ by no more
    /// than the sum of their bounds, on a seeded sample log-uniform over the
    /// whole domain, subnormals included.
    #[test]
    fn log_pow_dd_agrees_with_log_parts_dd() {
        let mut state = 0x5EED_0000_0000_0075_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        let bound = (LOG_POW_EPS + LOG_FAST_TOTAL) * 1.01;
        for _ in 0..65_536 {
            let x = f64::from_bits(1 + next() % 0x7FEF_FFFF_FFFF_FFFF);
            if x.to_bits() == 1.0_f64.to_bits() {
                continue;
            }
            let a = log_pow_dd(x);
            let b = log_kernel_dd(x);
            let d = ((a.hi - b.hi) + (a.lo - b.lo)).abs();
            assert!(
                d <= bound * b.hi.abs(),
                "the two kernels differ by {d:e} at {x:e}"
            );
        }
    }
}
