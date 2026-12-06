// src/algebraic/powers/rootn.rs

//! The nth root x^(1/n), in the `empirical` tier: correctly rounded on
//! every known hard case and proven correctly rounded over the regimes
//! listed under "What is proven"; elsewhere the claim is an estimate, never
//! a proof.
//!
//! # Specification
//!
//! IEEE 754-2019 section 9.2 (the rootn operation, Table 9.1, p. 59) and
//! N3220 section 7.12.7.8 (p. 258) with F.10.4.8 (p. 531) for the special
//! values:
//!
//! | x | n | Result |
//! |---|---|---|
//! | any, NaN included | 0 | the canonical NaN |
//! | NaN | n ≠ 0 | the canonical NaN |
//! | ±0 | odd n < 0 | ±∞ |
//! | ±0 | even n < 0 | +∞ |
//! | ±0 | odd n > 0 | ±0 |
//! | ±0 | even n > 0 | +0 |
//! | +∞ | n > 0 | +∞ |
//! | +∞ | n < 0 | +0 |
//! | −∞ | odd n > 0 | −∞ |
//! | −∞ | odd n < 0 | −0 |
//! | x < 0, −∞ included | even n | the canonical NaN |
//!
//! For x < 0 and odd n, the root is −`rootn(−x, n)`, the sign applied
//! exactly at the end. Parity comes from n's magnitude, taken without
//! negation, so `i64::MIN` (even) needs no special case.
//!
//! # Regimes, in evaluation order
//!
//! Write |x| = M·2^E′ with M odd, b the bit length of M, N = |n|, and
//! |x| = m·2^E with m in [1, 2), so E = E′ + b − 1.
//!
//! 1. **Special values** (the table above).
//! 2. **One operation:** n = 1 gives x, n = −1 gives 1/x, each correctly
//!    rounded by IEEE 754; 1/x overflows for the tiniest x, as it should.
//! 3. **Proven functions:** n = 2 gives `sqrt(x)`, n = −2 gives `rsqrt(x)`,
//!    and n = 3 gives `cbrt(x)`, bit for bit, since each is correctly
//!    rounded and the correctly rounded result is unique. The table differs
//!    from theirs only at −0, where `rootn(−0, 2)` is +0 and
//!    `rootn(−0, −2)` is +∞; both rows are taken in regime 1.
//! 4. **The near-1 rule** (below): the result is ±1.
//! 5. **Fast path** (below): a candidate, then two comparisons of
//!    midpoints' powers with x in double-double; an accepted result is
//!    final.
//! 6. **Accurate path** (below): the same comparisons with the 2,048-bit
//!    engine, exact where the powers fit and truncating beyond.
//!
//! # Range
//!
//! For x finite and nonzero, 2⁻¹⁰⁷⁴ ≤ |x| < 2¹⁰²⁴, so for N ≥ 3 the root
//! lies in [2⁻³⁵⁸, 2³⁴²]. Every result past regime 3 is a normal double at
//! 53-bit precision: none overflows, underflows, or is subnormal.
//!
//! # No ties and no exact comparisons
//!
//! For N ≥ 2, a midpoint μ between consecutive doubles is Q·2ᵏ with Q odd
//! and 54 bits long. μᴺ = Qᴺ·2^(kN) has an odd significand of more than 53
//! bits, so it isn't a double and can't equal x; and μ⁻ᴺ isn't dyadic, so
//! it can't either. Every comparison of a midpoint's power with x is
//! therefore strict, and no result is a tie. A result that is exact (x an
//! Nth power of a double) is a double, never a midpoint.
//!
//! # The decision: comparing midpoints
//!
//! Write y = |x|^(1/N) for n > 0 and y = |x|^(−1/N) for n < 0. The double
//! c is the correct rounding of y exactly when μ₋ < y < μ₊, with μ₋ and μ₊
//! the midpoints below and above c. Since the power is increasing,
//! y < μ ⇔ |x| < μᴺ for n > 0, and y < μ ⇔ 1 < μᴺ·|x| for n < 0. So each
//! midpoint is judged by the sign of
//!
//! - μᴺ − |x| for n > 0,
//! - μᴺ·|x| − 1 for n < 0,
//!
//! positive when y lies below μ. When the sign at μ₊ is positive and the
//! sign at μ₋ negative, c is the result. When both are negative, y lies
//! above μ₊ and c steps up one ulp; when both are positive, c steps down.
//! Two decided signs bracket y between consecutive midpoints, which is
//! correct rounding; no error bound on the root itself is needed.
//!
//! # The candidate
//!
//! The candidate affects only how many comparisons run, never the result.
//! It comes from an exponent split, log₂ y = s·(E + log₂ m)/N with s = ±1
//! the sign of n: q is the integer nearest s·E/N, r = s·E − qN with
//! |r| ≤ min(N/2, 1,075), and y = 2^q·2^φ with φ = (r + s·log₂ m)/N,
//! |φ| < 5/6. log₂ m comes from the series
//! ln m = 2·(z + z³/3 + z⁵/5 + …) with z = (m − 1)/(m + 1) (NIST Digital
//! Library of Mathematical Functions, 4.6.4), and 2^φ = e^(φ·ln 2) from
//! the exponential series (4.2.19) on φ·ln 2/16, squared four times. ln 2
//! is the same series at m = 2, summed at compile time. These are within about
//! 2⁻⁴⁶ of y. For N ≤ 2⁴², one Newton step for zᴺ = w in double-double
//! follows, z ← z·(1 + (w/zᴺ − 1)/N), which leaves the candidate within a
//! few ulps (quadratic convergence: the error after the step is about
//! (N − 1)/2 times the square of the error before it, below 2⁻⁵² for
//! N ≤ 2⁴²). For larger N, φ is below 2⁻³¹ and the series alone is within
//! a few ulps. Every step uses IEEE operations and integers only.
//!
//! # Fast path
//!
//! For N ≤ 2⁴², each midpoint's power is formed in double-double by the
//! iterated product of Kornerup, Lauter, Lefèvre, Louvet, and Muller
//! (Computing Correctly Rounded Integer Powers in Floating-Point
//! Arithmetic, ACM TOMS 37(1), 2010, Algorithm 5, p. 4:9), the same as
//! `pown`'s. μ is exact as a double-double (c plus half an ulp), so by the
//! induction of their Theorem 3 (p. 4:9) the power is within
//! (1 + η)^(N−1) − 1 of μᴺ, relative, with η = 7·2⁻¹⁰⁶ the double-double
//! multiplication's proven bound (`Dd::mul`). For n < 0 the product with
//! |x| is one more multiplication, so the bound is (1 + η)ᴺ − 1. The bound
//! used is ε = (N + [n < 0])·η·(1 + 2⁻²⁰), `pown`'s inflation, which
//! covers the binomial terms and the roundings of forming it; for
//! N ≤ 2⁴² it is at most 2⁻⁶⁰.
//!
//! The comparison with the target t (|x| for n > 0, 1 for n < 0) brings
//! the power's head into t's binade by an exact power of two, subtracts t
//! from the head (exact by Sterbenz's lemma when they are within a factor
//! of two, and otherwise far apart), and adds the low part, with one
//! rounding. A sign is decided when that difference exceeds ε·head·K with
//! K = 1 + 2⁻⁴⁰: K covers the rounding of the difference (u relative), of
//! the margin's two products, the low part (at most u of the head), and
//! the factor 1/(1 − ε). A decided sign is the exact comparison's sign. An
//! undecided sign sends the input to the accurate path, and so does a
//! candidate still unbracketed after 8 steps.
//!
//! # Accurate path
//!
//! Each midpoint μ = Q·2ᵏ, with Q odd and 54 bits long, is raised to N by
//! the engine (the `engine` module): for n > 0, Qᴺ truncated to
//! W = 2,048 bits; for n < 0, Qᴺ truncated to W = 2,048 − b bits, then
//! multiplied by M exactly, which fits the 2,048-bit operand. The power is
//! exact when no product was truncated, which holds whenever Qᴺ fits W:
//! 54·N ≤ 2,048 for n > 0 (N ≤ 37), and 54·N + b ≤ 2,048 for n < 0
//! (N ≤ 37 for b ≤ 50, N ≤ 36 for b from 51 to 53). In that regime the
//! comparison is between two integers aligned by their exponents, and it
//! is exact.
//!
//! Beyond it, the engine's result P is a lower bound with P ≤ Qᴺ·2^(−s) <
//! P·(1 + 2^(66−W)) (the engine's bound 2^(65−W) on the relative error,
//! and 1/(1 − a) < 1 + 2a). A sign is decided positive when P itself is
//! at least the target, and negative when the target exceeds the
//! interval's top, P·(1 + 2^(66−W)), tested exactly in integers as
//! (t − P)·2^(W−66) > P. If neither holds, the input lies within
//! 2^(66−W) of a midpoint's power, relative: the estimate's region
//! (below). There the sign is taken as negative, which is the sign of
//! P − t, so the result is a fixed function of the input.
//!
//! The candidate comes from the fast path, or for N > 2⁴² from the same
//! method, and steps as there, at most 8 times. Past that, the result is
//! found by bisection over the doubles in [2⁻⁵⁴⁰, 2⁵⁴⁰], judging each
//! pattern by its upper midpoint, in at most 63 steps.
//!
//! # The correct-rounding claim
//!
//! **What is proven.** The proof covers whole regimes for the first four
//! items and individual inputs for the fifth:
//! - The special values and n = ±1.
//! - n = 2, −2, and 3, by `sqrt`, `rsqrt`, and `cbrt`.
//! - The exact regime: every x with 54·N ≤ 2,048 for n > 0, and every x
//!   with 54·N + b ≤ 2,048 for n < 0.
//! - The near-1 rule: every input with L·2⁵⁴ ≤ N, where L = E + 1 for
//!   E ≥ 0 and L = −E for E < 0. Since |log₂|x|| ≤ L, for n > 0 and
//!   x ≥ 1 the root lies in [1, 2^(2⁻⁵⁴)), and 2^(2⁻⁵⁴) < 1 + 2⁻⁵⁴, below
//!   the midpoint 1 + 2⁻⁵³; for x < 1 it lies in (2^(−2⁻⁵⁴), 1], and
//!   2^(−2⁻⁵⁴) > 1 − 2⁻⁵⁴·ln 2 > 1 − 2⁻⁵⁴, above the midpoint 1 − 2⁻⁵⁴.
//!   For n < 0 the bounds are the reciprocals'. Either way the result is 1.
//!   The test is L·2⁵⁴ ≤ N in `u128`.
//! - Every input whose two final comparisons are both decided: on the fast
//!   path always, and on the accurate path beyond the exact regime
//!   whenever the target lies outside the interval.
//!
//! **The estimate.** An input reaches the estimate only if a comparison
//! beyond the exact regime goes undecided, which needs μᴺ within
//! 2^(66−W) of the target, relative, with W ≥ 1,995: y within 2⁻¹⁹²⁹/N of
//! a midpoint, relative. Under the assumption that the bits of y past the
//! rounding bit behave like random bits, that happens with probability
//! about 2^(54−1929) = 2⁻¹⁸⁷⁵ per input, and over all 2¹²⁸ inputs about
//! 2⁻¹⁷⁴⁷ are expected to be misrounded. This is an estimate, never a
//! proof. No published hard-case data exists for this function.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    reason = "exponents within ±2⁷⁵ in i128 and bit lengths below 2¹², every site argued; N as f64 is rounded only in the candidate, which can't change a result"
)]
#![allow(
    clippy::many_single_char_names,
    reason = "x, n, q, r, k, m, b, c, s, t, and z are the derivations' own symbols"
)]

use super::engine::{self, BITS, Big};
use super::pown::{INFLATE, N_FAST, iterate, odd_significand};
use super::{ETA, neg_pow2};
use crate::algebraic::cbrt::cbrt;
use crate::algebraic::rsqrt::rsqrt;
use crate::algebraic::sqrt::sqrt;
use crate::arith::dd::Dd;
use crate::arith::eft::two_sum;

// ===========================================================================
// Constants
// ===========================================================================

/// The canonical quiet NaN.
const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

/// The most steps a candidate takes on either path before giving up.
const MAX_STEPS: u32 = 8;

/// The fast comparisons' slack K (module docs).
const SLACK: f64 = 1.0 + neg_pow2(40);

/// The fast bound stays at or below 2⁻⁶⁰ for every N the fast path takes,
/// the product with |x| included, so 1/(1 − ε) is within K's slack.
const _: () = assert!(((N_FAST + 1) as f64 * ETA) * INFLATE <= neg_pow2(60));

/// 1/(2k + 1) for k = 0 to 12: the coefficients of the series
/// ln m = 2·Σ z²ᵏ⁺¹/(2k + 1) with z = (m − 1)/(m + 1) (DLMF 4.6.4), each
/// one division, formed at compile time. They serve only the candidate.
const INV_ODD: [f64; 13] = inv_odd();

/// 1/k! for k = 0 to 12: the exponential series (DLMF 4.2.19), formed at
/// compile time. They serve only the candidate.
const INV_FACT: [f64; 13] = inv_fact();

/// ln 2 = 2·atanh(1/3) (DLMF 4.6.4 with m = 2), summed
/// at compile time: with z² = 1/9, the 24 terms leave less than
/// 9⁻²⁴ < 2⁻⁷⁶. Within a few ulps, which serves only the candidate.
const LN2: f64 = ln2_series();

const fn ln2_series() -> f64 {
    let z = 1.0 / 3.0;
    let z2 = z * z;
    let mut s = 0.0;
    let mut k = 24;
    while k > 0 {
        k -= 1;
        s = s * z2 + 1.0 / (2 * k + 1) as f64;
    }
    2.0 * z * s
}

const fn inv_odd() -> [f64; 13] {
    let mut a = [0.0; 13];
    let mut k = 0;
    while k < 13 {
        a[k] = 1.0 / (2 * k + 1) as f64;
        k += 1;
    }
    a
}

const fn inv_fact() -> [f64; 13] {
    let mut a = [1.0; 13];
    let mut k = 1;
    while k < 13 {
        a[k] = a[k - 1] / k as f64;
        k += 1;
    }
    a
}

/// atanh z = Σ z²ᵏ⁺¹/(2k + 1) for |z| ≤ 1/5, half of DLMF 4.6.4's sum,
/// by Horner's rule from the smallest term.
const fn atanh_series(z: f64) -> f64 {
    let z2 = z * z;
    let mut s = 0.0;
    let mut i = 13;
    while i > 0 {
        i -= 1;
        s = s * z2 + INV_ODD[i];
    }
    z * s
}

/// Which regime decided a result, for the self-checks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Route {
    /// A special value.
    Special,
    /// One IEEE operation (n = ±1).
    Ieee,
    /// `sqrt`, `rsqrt`, or `cbrt` (n = 2, −2, 3).
    Delegated,
    /// The near-1 rule.
    NearOne,
    /// The fast path.
    Fast,
    /// The accurate path, every comparison exact.
    Exact,
    /// The accurate path, every comparison decided, some truncated.
    Truncated,
    /// The accurate path with an undecided comparison: the estimate.
    Estimate,
    /// The accurate path's bisection.
    Searched,
}

/// |x| for the general path: M·2^E′ with M odd and b bits long, and
/// m·2^E with m = M·2^(1−b) in [1, 2), E = E′ + b − 1.
#[derive(Clone, Copy)]
struct Base {
    m: u64,
    b: u32,
    e_unit: i128,
    bm: f64,
    be: i128,
}

// ===========================================================================
// rootn
// ===========================================================================

/// The nth root x^(1/n) for an integer n, rounded to nearest, ties to even.
///
/// Correctly rounded on every known hard case. Correct rounding is proven
/// for n = ±1; for n = 2, −2, and 3, where the result is that of
/// [`sqrt`](crate::f64::sqrt), [`rsqrt`](crate::f64::rsqrt), or
/// [`cbrt`](crate::f64::cbrt) bit for bit, apart from −0, where
/// `rootn(−0, 2)` is +0 and `rootn(−0, −2)` is +∞; wherever the powers of
/// the midpoints fit the 2,048-bit integer engine (54·|n| ≤ 2,048 for
/// n > 0 and 54·|n| + b ≤ 2,048 for n < 0, with b the bit length of x's odd
/// significand, so every |n| ≤ 36 and every n from 37 down to −37 when
/// b ≤ 50); for every input with L·2⁵⁴ ≤ |n|, where L bounds |log₂|x||
/// from x's exponent, where the result is 1 in magnitude; and for every
/// individual input whose comparisons are decided, which is every input in
/// practice. Elsewhere the chance that any input is misrounded is estimated
/// near 2⁻¹⁷⁴⁷, on the assumption that the bits of the exact root past the
/// rounding bit behave like random bits. That figure is an estimate, not a
/// proof. The special values follow N3220 F.10.4.8: `rootn(x, 0)` is the
/// canonical NaN for every x, and x < 0 with even n gives the canonical NaN.
#[must_use]
pub const fn rootn(x: f64, n: i64) -> f64 {
    rootn_routed(x, n).0
}

/// [`rootn`] with the regime that decided it.
pub(super) const fn rootn_routed(x: f64, n: i64) -> (f64, Route) {
    if let Some(v) = special(x, n) {
        return (v, Route::Special);
    }
    // x is finite and nonzero, n ≠ 0, and x > 0 unless n is odd.
    match n {
        1 => return (x, Route::Ieee),
        -1 => return (1.0 / x, Route::Ieee),
        2 => return (sqrt(x), Route::Delegated),
        -2 => return (rsqrt(x), Route::Delegated),
        3 => return (cbrt(x), Route::Delegated),
        _ => {}
    }
    let bits = x.to_bits();
    let negate = bits >> 63 == 1;
    let (mag, route) = magnitude(bits & !(1 << 63), n.unsigned_abs(), n < 0);
    (if negate { -mag } else { mag }, route)
}

/// The special-value rows (module docs), or `None` for finite nonzero x,
/// n ≠ 0, and x > 0 or n odd.
const fn special(x: f64, n: i64) -> Option<f64> {
    let nan = f64::from_bits(CANONICAL_NAN);
    if n == 0 || x.is_nan() {
        return Some(nan);
    }
    let bits = x.to_bits();
    let abs = bits & !(1 << 63);
    let neg = bits >> 63 == 1;
    let odd = n.unsigned_abs() & 1 == 1;
    if neg && !odd && abs != 0 {
        return Some(nan);
    }
    // Zero and infinity are reciprocal: ±∞ behaves as ±0 with n negated,
    // decided by comparing signs, never by negating n.
    let big = if abs == 0 {
        n < 0
    } else if abs == 0x7FF0_0000_0000_0000 {
        n > 0
    } else {
        return None;
    };
    let mag = if big { f64::INFINITY } else { 0.0 };
    Some(if odd && neg { -mag } else { mag })
}

/// The near-1 rule's test (module docs): L·2⁵⁴ ≤ N, with L ≤ 1,075, in
/// `u128`.
const fn near_one(be: i128, n_abs: u64) -> bool {
    let l = if be >= 0 { be + 1 } else { -be } as u128;
    l << 54 <= n_abs as u128
}

/// |x|^(±1/N) for finite nonzero |x| given by its bits, N ≥ 3 or n ≤ −3.
const fn magnitude(abs_bits: u64, n_abs: u64, recip: bool) -> (f64, Route) {
    let x = base(abs_bits);
    if near_one(x.be, n_abs) {
        return (1.0, Route::NearOne);
    }
    let c = candidate(&x, n_abs, recip);
    if n_abs <= N_FAST
        && let Some(v) = fast(&x, c, n_abs, recip)
    {
        return (v, Route::Fast);
    }
    accurate(&x, c, n_abs, recip)
}

/// The [`Base`] of a finite nonzero |x| given by its bits.
const fn base(abs_bits: u64) -> Base {
    let (m, e_unit) = odd_significand(abs_bits);
    let b = 64 - m.leading_zeros();
    Base {
        m,
        b,
        e_unit,
        // M·2^(1−b): exact, since M < 2⁵³.
        bm: m as f64 * f64::from_bits((1024 - b as u64) << 52),
        be: e_unit + (b as i128 - 1),
    }
}

// ===========================================================================
// The candidate
// ===========================================================================

/// 2ᵏ for |k| ≤ 1022, exactly.
const fn pow2(k: i128) -> f64 {
    f64::from_bits(((k + 1023) as u64) << 52)
}

/// log₂ m for m in [1, 2), within a few ulps (module docs).
const fn log2_approx(m: f64) -> f64 {
    let (mm, k) = if m > 1.5 { (m * 0.5, 1.0) } else { (m, 0.0) };
    // |z| ≤ 1/5, so z²ᵏ/(2k + 1) past k = 12 is below 2⁻⁶⁰.
    let z = (mm - 1.0) / (mm + 1.0);
    k + 2.0 * atanh_series(z) / LN2
}

/// 2^φ for |φ| < 1, within about 2⁻⁴⁶ (module docs).
const fn exp2_approx(phi: f64) -> f64 {
    let v = phi * LN2;
    let big = v > 0.0625 || v < -0.0625;
    let w = if big { v * 0.0625 } else { v };
    // |w| ≤ 1/16, so wᵏ/k! past k = 12 is below 2⁻⁸⁰.
    let mut s = 0.0;
    let mut i = 13;
    while i > 0 {
        i -= 1;
        s = s * w + INV_FACT[i];
    }
    if big {
        s = s * s;
        s = s * s;
        s = s * s;
        s = s * s;
    }
    s
}

/// A double near y (module docs). Any positive normal double would give
/// the same result, more slowly.
const fn candidate(x: &Base, n_abs: u64, recip: bool) -> f64 {
    let nn = n_abs as i128;
    let se = if recip { -x.be } else { x.be };
    // q = ⌊(2·se + N)/(2N)⌋, the integer nearest se/N, so |r| ≤ N/2; and
    // |r| ≤ |se| ≤ 1,075, since q = 0 whenever |se| < N/2.
    let num = 2 * se + nn;
    let den = 2 * nn;
    let q = if num >= 0 {
        num / den
    } else {
        -((den - 1 - num) / den)
    };
    let r = se - q * nn;
    let lam = log2_approx(x.bm);
    let phi = (r as f64 + if recip { -lam } else { lam }) / n_abs as f64;
    let mut z = exp2_approx(phi);
    if n_abs <= N_FAST {
        z = newton(x, z, q, n_abs, recip);
    }
    z * pow2(q)
}

/// One Newton step for zᴺ = w in double-double (module docs), where
/// (2^q·z)ᴺ = |x|^(±1): w = m·2^(E−qN) for n > 0, and for n < 0 the
/// equation zᴺ·|x| = 2^(−qN) is used instead. Returns z unchanged when the
/// ratio is not near 1.
const fn newton(x: &Base, z: f64, q: i128, n_abs: u64, recip: bool) -> f64 {
    let nn = n_abs as i128;
    let (zs, a) = if z < 1.0 { (z * 2.0, 1) } else { (z, 0) };
    let (v, cnt) = iterate(Dd::from_f64(zs), n_abs);
    let ez = cnt - a * nn;
    let (p, ep, t, et) = if recip {
        (v.mul(Dd::from_f64(x.bm)), ez + x.be, 1.0, -q * nn)
    } else {
        (v, ez, x.bm, x.be - q * nn)
    };
    let k = et - ep;
    if k < -2 || k > 2 {
        return z;
    }
    let d = ((t * pow2(k) - p.hi) - p.lo) / p.hi;
    if d > 0.0625 || d < -0.0625 {
        return z;
    }
    z + z * (d / n_abs as f64)
}

// ===========================================================================
// Midpoints
// ===========================================================================

/// c's integer significand C in [2⁵², 2⁵³) and exponent j, c = C·2ʲ, for a
/// positive normal c.
const fn parts(c: f64) -> (u64, i128) {
    let bits = c.to_bits();
    (
        (bits & ((1 << 52) - 1)) | 1 << 52,
        (bits >> 52) as i128 - 1075,
    )
}

/// The midpoint above c, as (Q, k) with μ = Q·2ᵏ, Q odd and 54 bits long.
const fn above(c: f64) -> (u64, i128) {
    let (cm, j) = parts(c);
    (2 * cm + 1, j - 1)
}

/// The midpoint below c, as (Q, k). Below a power of two the gap halves.
const fn below(c: f64) -> (u64, i128) {
    let (cm, j) = parts(c);
    if cm == 1 << 52 {
        ((1 << 54) - 1, j - 2)
    } else {
        (2 * cm - 1, j - 1)
    }
}

// ===========================================================================
// Fast path
// ===========================================================================

/// The fast path (module docs): the result when two decided comparisons
/// bracket y within 8 steps of c, `None` for the accurate path.
const fn fast(x: &Base, c: f64, n_abs: u64, recip: bool) -> Option<f64> {
    let rel = ((n_abs + recip as u64) as f64 * ETA) * INFLATE;
    let mut c = c;
    let mut known_up = 0;
    let mut known_down = 0;
    let mut steps = 0;
    loop {
        let up = if known_up != 0 {
            known_up
        } else {
            sigma_fast(above(c), x, n_abs, recip, rel)
        };
        if up == 0 {
            return None;
        }
        if up < 0 {
            // y lies above μ₊: the result is above c.
            if steps == MAX_STEPS {
                return None;
            }
            c = f64::from_bits(c.to_bits() + 1);
            steps += 1;
            known_down = up;
            known_up = 0;
            continue;
        }
        let down = if known_down != 0 {
            known_down
        } else {
            sigma_fast(below(c), x, n_abs, recip, rel)
        };
        if down == 0 {
            return None;
        }
        if down > 0 {
            // y lies below μ₋: the result is below c.
            if steps == MAX_STEPS {
                return None;
            }
            c = f64::from_bits(c.to_bits() - 1);
            steps += 1;
            known_up = down;
            known_down = 0;
            continue;
        }
        return Some(c);
    }
}

/// The midpoint Q·2⁻⁵³ in [1, 2] as an exact double-double: Q − 1 is even
/// with at most 53 significant bits, so both parts are exact, and the
/// error-free sum normalizes them.
const fn mid_dd(q: u64) -> Dd {
    let (hi, lo) = two_sum((q - 1) as f64 * neg_pow2(53), neg_pow2(53));
    Dd { hi, lo }
}

/// The sign of μᴺ − |x| (n > 0) or μᴺ·|x| − 1 (n < 0) in double-double:
/// +1 or −1 when decided outside the margin, 0 when not.
const fn sigma_fast(mid: (u64, i128), x: &Base, n_abs: u64, recip: bool, rel: f64) -> i32 {
    let (v, cnt) = iterate(mid_dd(mid.0), n_abs);
    let e = cnt + n_abs as i128 * (mid.1 + 53);
    if recip {
        compare_dd(v.mul(Dd::from_f64(x.bm)), e + x.be, 1.0, 0, rel)
    } else {
        compare_dd(v, e, x.bm, x.be, rel)
    }
}

/// The sign of a·2^ea − t·2^et for a double-double a with head in [1, 5)
/// and relative error at most `rel` against the exact value, and t in
/// [1, 2): decided when the difference exceeds the margin (module docs).
const fn compare_dd(a: Dd, ea: i128, t: f64, et: i128, rel: f64) -> i32 {
    let d = ea - et;
    if d >= 2 {
        return 1; // a·2^ea ≥ 2^(et+2)·(1 − u) > 2^(et+1) > t·2^et
    }
    if d <= -4 {
        return -1; // a·2^ea < 5·2^(et−4) < 2^et ≤ t·2^et
    }
    let s = pow2(d);
    let h = a.hi * s;
    let tot = (h - t) + a.lo * s;
    let margin = rel * h * SLACK;
    if tot > margin {
        1
    } else if tot < -margin {
        -1
    } else {
        0
    }
}

// ===========================================================================
// Accurate path
// ===========================================================================

/// The accurate path (module docs) from the candidate c.
#[inline(never)]
const fn accurate(x: &Base, c: f64, n_abs: u64, recip: bool) -> (f64, Route) {
    let mut c = c;
    let mut known_up = 0;
    let mut known_down = 0;
    let mut steps = 0;
    let mut truncated = false;
    let mut undecided = false;
    loop {
        let up = if known_up != 0 {
            known_up
        } else {
            let (s, ix) = sigma_accurate(above(c), x, n_abs, recip);
            truncated |= ix;
            undecided |= s == 0;
            if s == 0 { -1 } else { s }
        };
        if up < 0 {
            if steps == MAX_STEPS {
                break;
            }
            c = f64::from_bits(c.to_bits() + 1);
            steps += 1;
            known_down = up;
            known_up = 0;
            continue;
        }
        let down = if known_down != 0 {
            known_down
        } else {
            let (s, ix) = sigma_accurate(below(c), x, n_abs, recip);
            truncated |= ix;
            undecided |= s == 0;
            if s == 0 { -1 } else { s }
        };
        if down > 0 {
            if steps == MAX_STEPS {
                break;
            }
            c = f64::from_bits(c.to_bits() - 1);
            steps += 1;
            known_up = down;
            known_down = 0;
            continue;
        }
        let route = if undecided {
            Route::Estimate
        } else if truncated {
            Route::Truncated
        } else {
            Route::Exact
        };
        return (c, route);
    }
    (search(x, n_abs, recip), Route::Searched)
}

/// The bisection (module docs): the least double in [2⁻⁵⁴⁰, 2⁵⁴⁰] whose
/// upper midpoint lies above y, an undecided sign counting as negative.
/// The root lies in [2⁻³⁵⁸, 2³⁴²], so the top of the range qualifies.
const fn search(x: &Base, n_abs: u64, recip: bool) -> f64 {
    let mut lo = pow2(-540).to_bits();
    let mut hi = pow2(540).to_bits();
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if sigma_accurate(above(f64::from_bits(mid)), x, n_abs, recip).0 > 0 {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    f64::from_bits(lo)
}

/// The sign of μᴺ − |x| (n > 0) or μᴺ·|x| − 1 (n < 0) from the engine, and
/// whether the power was truncated: +1 or −1 when decided, 0 when the
/// target lies inside the truncation's interval.
const fn sigma_accurate(mid: (u64, i128), x: &Base, n_abs: u64, recip: bool) -> (i32, bool) {
    let nk = n_abs as i128 * mid.1;
    if recip {
        // W = 2,048 − b ≥ 1,995, so P·M has at most 2,048 bits.
        let cap = BITS - x.b as u64;
        let (p, s, inexact) = engine::power(mid.0, n_abs, cap);
        let a = p.mul_u64(x.m);
        (
            compare_big(&a, s + nk + x.e_unit, inexact, 1, 0, cap - 66),
            inexact,
        )
    } else {
        let (p, s, inexact) = engine::power(mid.0, n_abs, BITS);
        (
            compare_big(&p, s + nk, inexact, x.m, x.e_unit, BITS - 66),
            inexact,
        )
    }
}

/// The sign of A·2^ea − T·2^et for an integer A ≥ 1 and an odd T ≥ 1 below
/// 2⁶⁴, where the exact value lies in [A, A·(1 + 2⁻ᵍ))·2^ea (just A when
/// `inexact` is false): +1 or −1 when decided, 0 when T·2^et lies inside
/// the interval. **Preconditions:** A has at least as many bits as T, and
/// g ≥ 64.
const fn compare_big(a: &Big, ea: i128, inexact: bool, t: u64, et: i128, g: u64) -> i32 {
    let la = a.bit_len() as i128;
    let lt = (64 - t.leading_zeros()) as i128;
    // A·2^ea lies in [2^(ka−1), 2^ka), T·2^et in [2^(kt−1), 2^kt).
    let ka = la + ea;
    let kt = lt + et;
    if ka > kt {
        return 1;
    }
    if ka < kt - 1 {
        // The interval's top is below 2^ka·2 ≤ 2^(kt−1) ≤ T·2^et.
        return -1;
    }
    if ka == kt {
        // T·2^(et − ea) is an integer of la ≤ 2,048 bits.
        let tp = Big::from_u64(t).shl((et - ea) as u64);
        if a.cmp(&tp) >= 0 {
            return 1;
        }
        if !inexact {
            return -1;
        }
        let mut d = tp;
        d.sub_assign(a);
        return if exceeds(&d, g, a) { -1 } else { 0 };
    }
    // ka = kt − 1: A·2^ea < 2^ka ≤ T·2^et.
    if !inexact {
        return -1;
    }
    if t != 1 {
        // T·2^et ≥ 2^ka + 2^et, and the interval's top is below
        // 2^ka + 2^(ka−g) ≤ 2^ka + 2^et, since lt ≤ 64 ≤ g.
        return -1;
    }
    let d = a.pow2_minus(a.bit_len());
    if exceeds(&d, g, a) { -1 } else { 0 }
}

/// Whether D·2ᵍ > A, exactly, by bit lengths and one aligned comparison.
const fn exceeds(d: &Big, g: u64, a: &Big) -> bool {
    if d.is_zero() {
        return false;
    }
    let ld = d.bit_len() + g;
    let la = a.bit_len();
    if ld != la {
        return ld > la;
    }
    // ld = la ≤ 2,048, so the shift fits.
    d.shl(g).cmp(a) > 0
}

#[cfg(test)]
mod tests {
    use super::super::engine::{BITS, Big};
    use super::super::pown::iterate;
    use super::{
        Base, Dd, ETA, INFLATE, LN2, Route, above, accurate, base, below, candidate, compare_big,
        compare_dd, exceeds, fast, mid_dd, neg_pow2, rootn_routed, search, sigma_accurate,
        sigma_fast,
    };

    /// `SplitMix64`.
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }

        /// N in one of five bands: 3..=37, 38..=1,000, 1,001..=2²⁰,
        /// 2²⁰..=2⁴², and past 2⁴².
        fn n_abs(&mut self, band: u64) -> u64 {
            match band % 5 {
                0 => 3 + self.next() % 35,
                1 => 38 + self.next() % 963,
                2 => 1001 + self.next() % (1 << 20),
                3 => (1 << 20) + self.next() % (1 << 42),
                _ => (1 << 42) + 1 + self.next() % ((1 << 62) - (1 << 42)),
            }
        }

        /// A positive finite nonzero x of random bits.
        fn x(&mut self) -> f64 {
            loop {
                let x = f64::from_bits(self.next() & 0x7FEF_FFFF_FFFF_FFFF);
                if x > 0.0 {
                    return x;
                }
            }
        }
    }

    fn base_of(x: f64) -> Base {
        base(x.to_bits() & !(1 << 63))
    }

    fn fast_rel(n_abs: u64, recip: bool) -> f64 {
        ((n_abs + u64::from(recip)) as f64 * ETA) * INFLATE
    }

    /// The candidate is within 4 ulps of the result in every band, Newton
    /// step included for N ≤ 2⁴² and the series alone beyond.
    #[test]
    fn rootn_candidate_is_within_four_ulps() {
        let mut rng = Rng(0x0C0D_0001);
        for band in 0..5 {
            let mut worst = 0;
            for _ in 0..600 {
                let x = rng.x();
                let n_abs = rng.n_abs(band);
                let recip = rng.next() & 1 == 1;
                let n = if recip { -(n_abs as i64) } else { n_abs as i64 };
                let (v, route) = rootn_routed(x, n);
                if route == Route::NearOne {
                    continue;
                }
                let c = candidate(&base_of(x), n_abs, recip);
                let d = c.to_bits().abs_diff(v.to_bits());
                worst = worst.max(d);
                assert!(d <= 4, "x = {x:e}, n = {n}: candidate {d} ulps away");
            }
            assert!(worst <= 4, "band {band}");
        }
    }

    #[test]
    fn rootn_ln2_is_within_two_ulps() {
        let d = LN2.to_bits().abs_diff(core::f64::consts::LN_2.to_bits());
        assert!(d <= 2, "ln 2 is {d} ulps away");
    }

    /// Every result the fast path accepts is the accurate path's, from the
    /// same candidate, and the accurate path never needs its bisection.
    #[test]
    fn rootn_fast_path_agrees_with_the_accurate_path() {
        let mut rng = Rng(0x0C0D_0002);
        let mut accepted = 0;
        for i in 0..3000 {
            let x = rng.x();
            let n_abs = rng.n_abs(i % 4);
            let recip = rng.next() & 1 == 1;
            let b = base_of(x);
            if super::near_one(b.be, n_abs) {
                continue;
            }
            let c = candidate(&b, n_abs, recip);
            let (w, route) = accurate(&b, c, n_abs, recip);
            assert!(
                matches!(route, Route::Exact | Route::Truncated),
                "x = {x:e}, N = {n_abs}, recip = {recip}: {route:?}"
            );
            if let Some(v) = fast(&b, c, n_abs, recip) {
                accepted += 1;
                assert_eq!(v.to_bits(), w.to_bits(), "x = {x:e}, N = {n_abs}");
            }
        }
        assert!(accepted > 2500, "the fast path accepted only {accepted}");
    }

    /// x = RN(μᴺ) puts the root within about 2⁻⁵⁴/N of the midpoint μ, the
    /// closest cases available without a search. The engine's signs at μ
    /// and at its neighbors agree with the double-double's wherever the
    /// latter decides, and the result rounds to the side the signs say.
    #[test]
    fn rootn_engine_comparisons_agree_with_the_fast_ones() {
        let mut rng = Rng(0x0C0D_0003);
        let mut compared = 0;
        for i in 0..400 {
            let n_abs = if i % 2 == 0 {
                3 + rng.next() % 40
            } else {
                41 + rng.next() % 3000
            };
            // c with a random significand near 1, so μᴺ stays in range.
            let c = f64::from_bits(0x3FF0_0000_0000_0000 | (rng.next() >> 12));
            let mid = above(c);
            let (v, e) = iterate(mid_dd(mid.0), n_abs);
            let e = e + i128::from(n_abs) * (mid.1 + 53);
            if !(-1000..1000).contains(&e) {
                continue;
            }
            let x = v.hi * f64::from_bits(((e + 1023) as u64) << 52);
            let b = base_of(x);
            for m in [below(c), above(c), above(f64::from_bits(c.to_bits() + 1))] {
                let s = sigma_fast(m, &b, n_abs, false, fast_rel(n_abs, false));
                let (t, _) = sigma_accurate(m, &b, n_abs, false);
                assert_ne!(t, 0, "N = {n_abs}");
                if s != 0 {
                    assert_eq!(s, t, "N = {n_abs}, c = {c:e}");
                    compared += 1;
                }
            }
            // The root lies on the side of μ the sign at μ says.
            let (t, _) = sigma_accurate(mid, &b, n_abs, false);
            let r = rootn_routed(x, n_abs as i64).0;
            let want = if t > 0 {
                c
            } else {
                f64::from_bits(c.to_bits() + 1)
            };
            assert_eq!(r.to_bits(), want.to_bits(), "N = {n_abs}, c = {c:e}");
        }
        assert!(compared > 800, "only {compared} comparisons decided");
    }

    /// The truncated comparison keeps the whole interval [A, A·(1 + 2⁻ᵍ)):
    /// a target inside it is undecided, one past its top is decided, and
    /// an exact A decides both.
    #[test]
    fn rootn_truncated_comparison_keeps_its_interval() {
        let g = BITS - 66;
        let t: u64 = (1 << 52) | 1;
        // T' = t·2¹⁹⁹⁵ (2,048 bits). A = T' − 1: inside the interval.
        let tp = Big::from_u64(t).shl(1995);
        let mut a = tp;
        a.sub_assign(&Big::from_u64(1));
        assert_eq!(compare_big(&a, 0, true, t, 1995, g), 0);
        assert_eq!(compare_big(&a, 0, false, t, 1995, g), -1);
        // A = T' − 2⁷⁰: (T' − A)·2ᵍ = 2²⁰⁵² > A, past the top.
        let mut a = tp;
        a.sub_assign(&Big::pow2(70));
        assert_eq!(compare_big(&a, 0, true, t, 1995, g), -1);
        // A = T': at least the target, decided either way.
        assert_eq!(compare_big(&tp, 0, true, t, 1995, g), 1);
        // A one binade below a power-of-two target: A = 2²⁰⁴⁷ − 1 against
        // 2²⁰⁴⁷, and A = 2²⁰⁴⁸ − 1 against 2²⁰⁴⁸ (the complement at the
        // full width).
        let mut a = Big::pow2(2047);
        a.sub_assign(&Big::from_u64(1));
        assert_eq!(compare_big(&a, 0, true, 1, 2047, g), 0);
        assert_eq!(compare_big(&a, 0, false, 1, 2047, g), -1);
        let full = Big::from_u64(1).pow2_minus(BITS); // 2²⁰⁴⁸ − 1
        assert_eq!(full.bit_len(), BITS);
        assert_eq!(compare_big(&full, 0, true, 1, 2048, g), 0);
        assert_eq!(compare_big(&full, 0, true, 1, 2049, g), -1);
        // An odd target above 1 one binade up is always decided.
        assert_eq!(compare_big(&full, 0, true, 3, 2047, g), -1);
        // exceeds is strict: D·2ᵍ = A is not past the top.
        let a = Big::pow2(g);
        assert!(!exceeds(&Big::from_u64(1), g, &a));
        let mut a = a;
        a.sub_assign(&Big::from_u64(1));
        assert!(exceeds(&Big::from_u64(1), g, &a));
    }

    /// The fast path reaches the result from a candidate up to 4 ulps away
    /// on either side, stepping toward y, and the accurate path from 8.
    #[test]
    fn rootn_both_paths_step_toward_the_result() {
        let mut rng = Rng(0x0C0D_0005);
        for i in 0..300 {
            let x = rng.x();
            let n_abs = rng.n_abs(i % 4);
            let recip = rng.next() & 1 == 1;
            let b = base_of(x);
            if super::near_one(b.be, n_abs) {
                continue;
            }
            let want = candidate(&b, n_abs, recip);
            let want = fast(&b, want, n_abs, recip).expect("decided");
            for k in [1_i64, 2, 4, -1, -2, -4] {
                let c = f64::from_bits(want.to_bits().wrapping_add_signed(k));
                assert_eq!(
                    fast(&b, c, n_abs, recip).map(f64::to_bits),
                    Some(want.to_bits()),
                    "x = {x:e}, N = {n_abs}, start {k}"
                );
            }
            if i % 10 == 0 {
                for k in [8_i64, -8] {
                    let c = f64::from_bits(want.to_bits().wrapping_add_signed(k));
                    let (v, route) = accurate(&b, c, n_abs, recip);
                    assert_eq!(v.to_bits(), want.to_bits(), "x = {x:e}, N = {n_abs}");
                    assert_ne!(route, Route::Searched);
                }
            }
        }
    }

    /// Below a power of two the gap halves: the midpoint below 2 is
    /// 2 − 2⁻⁵³, not the double 2 − 2⁻⁵². x = (2 − 2⁻⁵²)³⁷ has the exact root
    /// 2 − 2⁻⁵², which lies below that midpoint, so from the candidate 2 the
    /// fast path steps down and decides.
    #[test]
    fn rootn_midpoint_below_a_power_of_two_halves_the_gap() {
        assert_eq!(below(2.0), ((1 << 54) - 1, -53));
        assert_eq!(above(2.0), ((1 << 53) + 1, -52));
        let y = f64::from_bits(0x3FFF_FFFF_FFFF_FFFF);
        let x = super::super::pown::pown(y, 37);
        let b = base_of(x);
        assert_eq!(
            fast(&b, 2.0, 37, false).map(f64::to_bits),
            Some(y.to_bits())
        );
    }

    /// The bisection alone, on the constructed near-midpoint cases (x the
    /// double nearest μⁿ for a midpoint μ, so the root lies within about
    /// 2⁻⁵⁴/|n| of μ) and the exact regime's edges. No sweep reaches the
    /// bisection, so this is its only check: each result must equal the
    /// expected bits, which the exact decider fixed (the shipped named
    /// cases).
    #[test]
    fn rootn_bisection_alone_decides_the_constructed_cases() {
        const DECIDED: [(u64, i64, u64); 28] = [
            (0x3FF0_0000_0000_0005, 3, 0x3FF0_0000_0000_0002),
            (0x3FD6_A09E_667F_3BCA, -3, 0x3FF6_A09E_667F_3BCD),
            (0x402F_2D4A_4563_5640, 5, 0x3FFB_B67A_E858_4CAA),
            (0x3FA0_0000_0000_0001, -5, 0x4000_0000_0000_0000),
            (0x4011_7C26_D621_0E71, 7, 0x3FF3_C0CA_428C_59FB),
            (0x3FA1_A25C_D6ED_9097, -7, 0x3FF9_E377_9B97_F4A8),
            (0x3FF0_0000_0000_0014, 13, 0x3FF0_0000_0000_0002),
            (0x3F86_A09E_667F_3BC0, -13, 0x3FF6_A09E_667F_3BCE),
            (0x4105_9FD8_0000_0001, 22, 0x3FFB_B67A_E858_4CAB),
            (0x3E90_0000_0000_0006, -22, 0x3FFF_FFFF_FFFF_FFFF),
            (0x4090_5C75_6E8C_C308, 33, 0x3FF3_C0CA_428C_59FB),
            (0x3E81_07B6_1059_9DDF, -33, 0x3FF9_E377_9B97_F4A8),
            (0x3FF0_0000_0000_0036, 36, 0x3FF0_0000_0000_0001),
            (0x3ECF_FFFF_FFFF_FFD0, -36, 0x3FF6_A09E_667F_3BCE),
            (0x41C3_FF91_516B_ABC5, 37, 0x3FFB_B67A_E858_4CAA),
            (0x3DA0_0000_0000_0009, -37, 0x4000_0000_0000_0000),
            (0x40A7_7630_DD1A_AAAE, 38, 0x3FF3_C0CA_428C_59FC),
            (0x3E48_91D6_AE7B_C396, -38, 0x3FF9_E377_9B97_F4A9),
            (0x3FF0_0000_0000_0096, 100, 0x3FF0_0000_0000_0001),
            (0x3CCF_FFFF_FFFF_FF7C, -100, 0x3FF6_A09E_667F_3BCD),
            (0x7176_55D2_CE05_641E, 1000, 0x3FFB_B67A_E858_4CAA),
            (0x0170_0000_0000_00FA, -1000, 0x4000_0000_0000_0000),
            (0x423F_FFFF_FFFF_FFDB, 37, 0x3FFF_FFFF_FFFF_FFFF),
            (0x424F_FFFF_FFFF_FFDA, 38, 0x3FFF_FFFF_FFFF_FFFF),
            (0x3DB0_0000_03F2_1151, -36, 0x3FFF_FFFF_FFC7_E298),
            (0x3DA0_0000_0000_0013, -37, 0x3FFF_FFFF_FFFF_FFFF),
            (0x3FFF_FFFF_FFFF_FFF8, -37, 0x3FEF_67F6_47B0_3F66),
            (0x3FFF_FFFF_FFFF_FFF8, -38, 0x3FEF_6BED_38CD_377D),
        ];
        for (xb, n, want) in DECIDED {
            let x = f64::from_bits(xb);
            let b = base_of(x);
            let r = search(&b, n.unsigned_abs(), n < 0);
            let r = if x < 0.0 { -r } else { r };
            assert_eq!(r.to_bits(), want, "search({xb:#018x}, {n})");
        }
    }

    /// The fast comparison keeps its margin: a power within ε of the target
    /// is undecided, and one twice ε away is decided.
    #[test]
    fn rootn_fast_comparison_keeps_its_margin() {
        let rel = neg_pow2(80);
        let t = 1.5;
        for (lo, want) in [
            (t * rel * 0.5, 0),
            (-t * rel * 0.5, 0),
            (t * rel * 2.0, 1),
            (-t * rel * 2.0, -1),
        ] {
            let a = Dd { hi: t, lo };
            assert_eq!(compare_dd(a, 0, t, 0, rel), want, "lo = {lo:e}");
        }
        // Exponents two binades apart decide without a subtraction.
        let a = Dd { hi: 1.0, lo: 0.0 };
        assert_eq!(compare_dd(a, 2, 1.99, 0, rel), 1);
        assert_eq!(compare_dd(Dd { hi: 4.9, lo: 0.0 }, -4, 1.0, 0, rel), -1);
    }

    #[test]
    fn rootn_delegations_are_taken() {
        for x in [0.1, 2.0, 7.0e300, 3.0e-310] {
            assert_eq!(rootn_routed(x, 2).1, Route::Delegated);
            assert_eq!(rootn_routed(x, -2).1, Route::Delegated);
            assert_eq!(rootn_routed(x, 3).1, Route::Delegated);
            assert_eq!(rootn_routed(-x, 3).1, Route::Delegated);
            assert_ne!(rootn_routed(x, -3).1, Route::Delegated);
            assert_ne!(rootn_routed(x, 4).1, Route::Delegated);
        }
    }

    #[test]
    fn rootn_decline_fraction_is_small() {
        let mut rng = Rng(0x0C0D_0004);
        let (mut counted, mut declined) = (0, 0);
        while counted < 65_536 {
            let x = rng.x();
            let n_abs = rng.n_abs(counted % 4);
            let n = if rng.next() & 1 == 1 {
                -(n_abs as i64)
            } else {
                n_abs as i64
            };
            let (_, route) = rootn_routed(x, n);
            if matches!(route, Route::NearOne | Route::Delegated) {
                continue;
            }
            counted += 1;
            if !matches!(route, Route::Fast) {
                declined += 1;
            }
        }
        assert!(declined <= 4, "{declined} of 65,536 declined");
    }

    /// The exact regime's edges as built: 54·N ≤ 2,048 for n > 0, and
    /// 54·N + b ≤ 2,048 for n < 0. Significands of all ones make Q as
    /// large as it gets, so the power is as long as it gets.
    #[test]
    fn rootn_exact_regime_reaches_its_edges() {
        let route = |x: f64, n_abs: u64, recip: bool| {
            let b = base_of(x);
            let c = candidate(&b, n_abs, recip);
            accurate(&b, c, n_abs, recip).1
        };
        // y = 2 − 2⁻⁵², so both midpoints have Q near 2⁵⁴.
        let y = f64::from_bits(0x3FFF_FFFF_FFFF_FFFF);
        let x37 = super::super::pown::pown(y, 37);
        let x38 = super::super::pown::pown(y, 38);
        assert_eq!(route(x37, 37, false), Route::Exact);
        assert_eq!(route(x38, 38, false), Route::Truncated);
        // n < 0 with b = 53: x = y⁻ᴺ for y just below 2, the first such y
        // whose x has a 53-bit odd significand.
        for n_abs in [36_u64, 37] {
            let mut k = 1;
            let x = loop {
                let y = f64::from_bits(0x4000_0000_0000_0000 - k);
                let x = super::super::pown::pown(y, -(n_abs as i64));
                if base_of(x).b == 53 {
                    break x;
                }
                k += 1;
            };
            let want = if n_abs == 36 {
                Route::Exact
            } else {
                Route::Truncated
            };
            assert_eq!(route(x, n_abs, true), want, "N = {n_abs}");
        }
        // n < 0 with b = 50: N = 37 stays exact for every x.
        let x50 = f64::from_bits(0x3FFF_FFFF_FFFF_FFF8);
        assert_eq!(base_of(x50).b, 50);
        assert_eq!(route(x50, 37, true), Route::Exact);
        assert_eq!(route(x50, 38, true), Route::Truncated);
    }
}
