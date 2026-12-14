// src/algebraic/powers/pown.rs

//! The integer power xⁿ, in the `empirical` tier: correctly rounded on
//! every known hard case and proven correctly rounded over the regimes
//! listed under "What is proven"; elsewhere the claim is an estimate,
//! never a proof.
//!
//! # Specification
//!
//! IEEE 754-2019 section 9.2 (the pown operation, Table 9.1, p. 59) and
//! N3220 section 7.12.7.6 with F.10.4.6 for the special values:
//!
//! | x | n | Result |
//! |---|---|---|
//! | any, NaN included | 0 | 1 |
//! | NaN | n ≠ 0 | the canonical NaN |
//! | ±0 | odd n < 0 | ±∞ |
//! | ±0 | even n < 0 | +∞ |
//! | ±0 | odd n > 0 | ±0 |
//! | ±0 | even n > 0 | +0 |
//! | ±∞ | n ≠ 0 | as `pown(±0, −n)`, by parity and sign |
//!
//! The computation runs on |x|; the sign is x's for odd n and + for even
//! n, applied exactly at the end, so `pown(−x, n)` = ±`pown(x, n)` bit for
//! bit, overflow and underflow included. Parity comes from n's magnitude,
//! taken without negation, so negative odd n and `i64::MIN` (even) need no
//! special case.
//!
//! # Regimes, in evaluation order
//!
//! Write |x| = M·2^E′ with M odd, b = bit length of M, N = |n|, and
//! E = E′ + b − 1 the binary exponent of |x|.
//!
//! 1. **Special values** (the table above).
//! 2. **One operation:** n = 1 gives x, n = 2 gives x·x, n = −1 gives 1/x,
//!    each correctly rounded by IEEE 754.
//! 3. **Powers of two** (M = 1): xⁿ = 2ᵀ with T = n·E′ exactly (in
//!    `i128`). T ≥ 1024 overflows, −1074 ≤ T ≤ 1023 is exact, T = −1075 is
//!    the one tie (between 0 and the least subnormal, to the even 0), and
//!    T < −1075 underflows to 0.
//! 4. **Coarse range:** |x| lies strictly inside (2^E, 2^(E+1)), so for
//!    n > 0, n·E ≥ 1024 overflows and n·(E + 1) ≤ −1075 underflows to 0;
//!    for n < 0 the same with E and E + 1 exchanged. The bounds are strict,
//!    so no boundary case reaches them.
//! 5. **Fast path** (below); an accepted result is final.
//! 6. **Accurate path:** the 2,048-bit engine (the `engine` module), exact
//!    where the power fits and truncating beyond.
//!
//! # Fast path
//!
//! m = M·2^(1−b) in [1, 2) is raised to N by the iterated product of
//! Kornerup, Lauter, Lefèvre, Louvet, and Muller (Computing Correctly
//! Rounded Integer Powers in Floating-Point Arithmetic, ACM TOMS 37(1),
//! 2010, Algorithm 5, p. 4:9) with the double-double multiplication. After
//! each product the value is rescaled into [1, 2) by an exact power of
//! two, and an `i128` exponent per variable absorbs it, so no intermediate
//! can overflow or underflow whatever N is. By the induction of their
//! Theorem 3 (p. 4:9) the product is m^N·(1 + α) with
//! |α| ≤ (1 + η)^(N−1) − 1, where η = 7·2⁻¹⁰⁶ is the double-double
//! multiplication's proven bound (`Dd::mul`). For n < 0 the reciprocal by
//! `Dd::div` adds its proven 16·2⁻¹⁰⁶, and the quotient's error is
//! (|α| + |δ|)/(1 − |α|). The bound used, `FAST_REL`, is (N·η + δ)·(1 + 2⁻²⁰),
//! which covers (1 + η)^(N−1) − 1 ≤ (N − 1)·η/(1 − (N − 1)·η), the
//! quotient's denominator, and the roundings of forming it.
//!
//! The result's binary exponent T is known from the counters. For
//! −1022 ≤ T ≤ 1023 and N ≤ 2⁴², where the bound is below 2⁻⁶⁰, Ziv's
//! rounding test decides the significand and the scaling by 2ᵀ is exact; a
//! significand of 2 at T = 1023 overflows, which is correct, since every
//! value it covers is at least 2¹⁰²⁴·(1 − 2⁻⁵⁴). For every N the bound is
//! below 2⁻³⁹, so T ≥ 1025 overflows (the value is above 2¹⁰²⁴) and
//! T < −1076 underflows to 0 (the value is below 2⁻¹⁰⁷⁵). T = 1024
//! overflows only when the bound is at most 2⁻⁵⁵: the value is then at
//! least 2¹⁰²⁴·(1 − 2⁻⁵⁵), above the overflow threshold 2¹⁰²⁴·(1 − 2⁻⁵⁴).
//! A larger bound (N > 2⁴²) leaves values below the threshold, whose
//! correct result is the largest finite double, so they go to the accurate
//! path. Results that may be subnormal
//! (−1076 ≤ T ≤ −1023) skip the test and go to the accurate path, which rounds
//! at their own precision. An accepted result is correctly rounded: the
//! bound is rigorous and the test exact.
//!
//! # Accurate path
//!
//! **n > 0.** P·2ˢ = M^N from the engine with products truncated to
//! 2,048 bits. When b·N ≤ 2,048, every intermediate fits, nothing is
//! truncated, and P = M^N exactly: xⁿ = P·2^(N·E′) is a dyadic number, and
//! its top bits with a sticky bit give the correct rounding at the result's
//! precision (53 bits, or fewer for a subnormal result), ties to even and
//! overflow included. Beyond that reach P is a lower bound with relative
//! error below 2⁻¹⁹⁸³, and the sticky bit is set.
//!
//! **n < 0.** P from the engine with products truncated to 1,994 bits,
//! then ⌊2ᴷ/P⌋ by exact restoring division, with the remainder as the
//! sticky bit, so the reciprocal of P is rounded exactly once. When
//! b·N ≤ 1,994, P = M^N exactly and the result is the correct rounding of
//! xⁿ. No tie exists for n < 0: M^N is odd and greater than 1, so xⁿ is not
//! dyadic. Beyond the reach, P's error is below 2⁻¹⁹²⁹ and the
//! reciprocal's below 2⁻¹⁹²⁸.
//!
//! **Reach.** The power is exact whenever M^N fits; b·N ≤ 2,048 (n > 0)
//! or b·N ≤ 1,994 (n < 0) suffices. b = 53 reaches n ≤ 38 and n ≥ −37;
//! b = 2 reaches at least n ≤ 1,024 and n ≥ −997 (M = 3 in fact reaches
//! n ≤ 1,292 and n ≥ −1,258). Beyond the reach no tie and no exact result
//! exists: for
//! n > 0, M^N is odd with more than 54 bits, so it is neither a double nor
//! a midpoint, and for n < 0, xⁿ is not dyadic. Every value sitting
//! exactly on a rounding boundary is therefore inside the exact regime.
//!
//! # The correct-rounding claim
//!
//! **What is proven.**
//! - The special values and regimes 2 to 4.
//! - Every input the fast path accepts.
//! - The exact regime: every (x, n) with b·N ≤ 2,048 for n > 0, or
//!   b·N ≤ 1,994 for n < 0, at any result precision, subnormal and
//!   overflow included.
//! - Every input with 3 ≤ n ≤ 1,035, at any result precision. Table 12.17
//!   of the Handbook of Floating-Point Arithmetic (Muller et al., 2010,
//!   p. 459, with section 12.5.2 on p. 458) gives, for each such n, the
//!   longest run of identical bits after the rounding bit of xⁿ over all
//!   x in [1, 2): at most 63, at n = 952. Kornerup et al.'s Table I
//!   (p. 4:7) is the n ≤ 733 part of the same search (at most 61, at
//!   n = 458). Since (2x)ⁿ = 2ⁿ·xⁿ, the bound holds in every binade
//!   (Kornerup et al., section 2, pp. 4:4-4:6). So xⁿ lies more than
//!   2⁻¹¹⁷ of its significand from every 53-bit midpoint. It also lies that
//!   far from every 53-bit double: the run counts identical bits whichever
//!   value repeats. A rounding boundary at a subnormal precision p ≤ 52 is
//!   a p-bit midpoint, with at most p + 1 ≤ 53 significant bits, so it is a
//!   53-bit double. Either way the accurate path's error, below 2⁻¹⁹²⁸, decides
//!   the rounding. (The Handbook's footnote 9 on p. 458 notes the
//!   subnormal case without proof; the argument above is the proof.)
//!
//! **The estimate.** Outside those regimes, the claim rests on an
//! assumption: past the rounding bit, the bits of xⁿ behave like random
//! bits. There are at most 2¹²⁸ inputs. The accurate path's error, below
//! 2⁻¹⁹²⁸ relative, resolves at least 1,928 − 54 = 1,874 bits past the
//! rounding bit, so about 2^(128 − 1874) = 2⁻¹⁷⁴⁶ inputs are expected to be
//! misrounded. This is an estimate, never a proof. The published runs
//! support the assumption: for 3 ≤ n ≤ 1,035 they cluster between 48 and
//! 55 bits, about the longest a random run reaches over 2⁵² significands.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    reason = "exponents within ±2⁷⁵ in i128, narrowed only once inside the format's range; N as f64 rounds by at most 2⁻⁵³, covered by INFLATE; every site argued"
)]
#![allow(
    clippy::many_single_char_names,
    reason = "m, n, b, e, t, v, c, h, u and p are the derivations' own symbols"
)]
#![allow(
    clippy::float_cmp,
    reason = "the normalization compares a double-double's head with exact powers of two"
)]

use super::engine::{self, BITS, Big, DIV_MAX_BITS};
use super::{DIV, ETA, neg_pow2};
use crate::arith::dd::Dd;
use crate::arith::ziv::round_dd;
use crate::primitives::exact::round_parts;

// ===========================================================================
// Constants and their bounds
// ===========================================================================

// `ETA` (7u², `Dd::mul`) and `DIV` (16u², `Dd::div`) are in the family's
// module, shared with `compoundn`.

/// Covers (1 + η)^(N−1) − 1 ≤ (N − 1)·η/(1 − (N − 1)·η) with
/// (N − 1)·η < 2⁻⁴⁰ for every N < 2⁶³, the quotient's 1/(1 − |α|), and
/// the four roundings of forming the bound (N as a double, the product,
/// the sum, the product with this factor): (1 + 2⁻³⁹)²·(1 + 2⁻⁵³)⁴ is
/// below 1 + 2⁻²⁰.
pub(super) const INFLATE: f64 = 1.0 + neg_pow2(20);

/// The largest N for which the fast path's rounding test runs.
pub(super) const N_FAST: u64 = 1 << 42;

/// The fast bound at `N_FAST` stays below 2⁻⁶⁰: 2⁴²·7·2⁻¹⁰⁶ + 2⁻¹⁰² is
/// about 2⁻⁶¹·².
const _: () = assert!((N_FAST as f64 * ETA + DIV) * INFLATE <= neg_pow2(60));

/// The bound at any N (checked at 2⁶⁴, beyond the largest N = 2⁶³),
/// 2⁶⁴·η ≈ 2⁻³⁹·², stays below 2⁻³⁹, which the
/// overflow and underflow decisions use.
const _: () = assert!((u64::MAX as f64 * ETA + DIV) * INFLATE <= neg_pow2(39));

/// The largest fast bound for which T = 1024 is decided as overflow: the
/// value is then at least 2¹⁰²⁴·(1 − 2⁻⁵⁵), above the overflow threshold
/// 2¹⁰²⁴·(1 − 2⁻⁵⁴) (the midpoint between the largest finite double and
/// 2¹⁰²⁴, which rounds to the even 2¹⁰²⁴, so to +∞).
const OVF_REL: f64 = neg_pow2(55);

/// Every N the rounding test runs for has a bound within `OVF_REL`, so a
/// result reaching the test has T ≤ 1023.
const _: () = assert!((N_FAST as f64 * ETA + DIV) * INFLATE <= OVF_REL);

/// The truncation width for n > 0: the whole operand.
const W_POS: u64 = BITS;

/// The truncation width for n < 0: the largest divisor the exact division
/// takes.
const W_NEG: u64 = DIV_MAX_BITS;

/// The accurate path's relative error beyond the exact reach, as powers of two:
/// 2^(65−W) for the power (engine docs) and twice that for its reciprocal
/// (|1/(1 + α) − 1| ≤ 2|α|), the division adding none. Both must stay at
/// or below 2⁻¹⁹⁰⁰: they are 2⁻¹⁹⁸³ and 2⁻¹⁹²⁸.
const E_ACC_POS_LOG2: i64 = 65 - W_POS as i64;
const E_ACC_NEG_LOG2: i64 = 66 - W_NEG as i64;
const _: () = assert!(W_POS >= 1984 && W_NEG >= 1984);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const E_ACC_WITHIN_THE_ESTIMATE: () = assert!(E_ACC_POS_LOG2 <= -1900 && E_ACC_NEG_LOG2 <= -1900);

/// The canonical quiet NaN.
const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

/// Which regime decided a result, for the self-checks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Route {
    /// A special value.
    Special,
    /// One IEEE operation (n = 1, 2 or −1).
    Ieee,
    /// A power of two.
    PowerOfTwo,
    /// The coarse range test.
    Range,
    /// The fast path.
    Fast,
    /// The accurate path, exactly.
    Exact,
    /// The accurate path, beyond the exact reach.
    Truncated,
}

// ===========================================================================
// pown
// ===========================================================================

/// xⁿ for an integer n, rounded to nearest, ties to even.
///
/// Correctly rounded on every known hard case. Correct rounding is proven
/// for n = 0, ±1, and 2; for powers of two; for every n from 3 to 1,035;
/// wherever the exact power fits the 2,048-bit integer engine (b·|n| ≤
/// 2,048 for n > 0 and b·|n| ≤ 1,994 for n < 0, with b the bit length of
/// x's odd significand); and for every result the fast double-double path
/// accepts, at every result precision. Elsewhere the chance that any input
/// is misrounded is estimated near 2⁻¹⁷⁴⁶, on the assumption that the bits
/// of the exact result past the rounding bit behave like random bits. That
/// figure is an estimate, not a proof. The special values follow N3220
/// F.10.4.6; `pown(x, 0)` is 1 for every x, NaN included.
#[doc(alias = "powi")]
#[must_use]
pub const fn pown(x: f64, n: i64) -> f64 {
    pown_routed(x, n).0
}

/// [`pown`] with the regime that decided it.
pub(super) const fn pown_routed(x: f64, n: i64) -> (f64, Route) {
    if let Some(v) = special(x, n) {
        return (v, Route::Special);
    }
    // x is finite and nonzero from here on, and n ≠ 0.
    if n == 1 {
        return (x, Route::Ieee);
    }
    if n == 2 {
        return (x * x, Route::Ieee);
    }
    if n == -1 {
        return (1.0 / x, Route::Ieee);
    }
    let n_abs = n.unsigned_abs();
    let bits = x.to_bits();
    let negate = bits >> 63 == 1 && n_abs & 1 == 1;
    let (mag, route) = magnitude(bits & !(1 << 63), n_abs, n < 0);
    (if negate { -mag } else { mag }, route)
}

/// The special-value rows (module docs), or `None` for finite nonzero x
/// and n ≠ 0.
const fn special(x: f64, n: i64) -> Option<f64> {
    if n == 0 {
        return Some(1.0);
    }
    let bits = x.to_bits();
    let abs = bits & !(1 << 63);
    if abs > 0x7FF0_0000_0000_0000 {
        return Some(f64::from_bits(CANONICAL_NAN));
    }
    let odd = n.unsigned_abs() & 1 == 1;
    let neg = bits >> 63 == 1;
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

/// |x|ⁿ for finite nonzero |x| given by its bits, N = |n| ≥ 2 or n = −N
/// with N ≥ 2.
const fn magnitude(abs_bits: u64, n_abs: u64, recip: bool) -> (f64, Route) {
    let (m, e_unit) = odd_significand(abs_bits);
    let sn = if recip {
        -(n_abs as i128)
    } else {
        n_abs as i128
    };
    if m == 1 {
        return (power_of_two(sn * e_unit), Route::PowerOfTwo);
    }
    let b = 64 - m.leading_zeros();
    let e = e_unit + (b as i128 - 1);
    if let Some(v) = coarse_range(sn, e) {
        return (v, Route::Range);
    }
    if let Some(v) = fast(m, b, e, n_abs, recip) {
        return (v, Route::Fast);
    }
    accurate(m, e_unit, n_abs, recip)
}

/// |x| = M·2^E′ with M odd, from the bits of a finite nonzero |x|.
pub(super) const fn odd_significand(abs_bits: u64) -> (u64, i128) {
    let field = abs_bits >> 52;
    let frac = abs_bits & ((1 << 52) - 1);
    let (sig, e) = if field == 0 {
        (frac, -1074_i128)
    } else {
        (frac | 1 << 52, field as i128 - 1075)
    };
    let tz = sig.trailing_zeros();
    (sig >> tz, e + tz as i128)
}

/// 2ᵀ rounded: exact for −1074 ≤ T ≤ 1023, +∞ above, and 0 below, where
/// T = −1075 is the tie between 0 and the least subnormal, to the even 0.
const fn power_of_two(t: i128) -> f64 {
    if t >= 1024 {
        f64::INFINITY
    } else if t >= -1022 {
        f64::from_bits(((t + 1023) as u64) << 52)
    } else if t >= -1074 {
        f64::from_bits(1 << (t + 1074))
    } else {
        0.0
    }
}

/// The coarse range test (module docs, regime 4), with sn the signed n and
/// e the binary exponent of |x|, which lies strictly between 2^e and
/// 2^(e+1).
pub(super) const fn coarse_range(sn: i128, e: i128) -> Option<f64> {
    let (low, high) = if sn > 0 {
        (sn * e, sn * (e + 1))
    } else {
        (sn * (e + 1), sn * e)
    };
    // |x|ⁿ lies strictly between 2^low and 2^high.
    if low >= 1024 {
        Some(f64::INFINITY)
    } else if high <= -1075 {
        Some(0.0)
    } else {
        None
    }
}

// ===========================================================================
// Fast path
// ===========================================================================

/// One double-double product rescaled into [1, 2): returns the product and
/// its added exponent (0 or 1). Operands in [1, 2·(1 + 2⁻⁵⁰)) give a
/// product below 4·(1 + 2⁻⁴⁹), so one halving suffices.
const fn mul_rescaled(a: Dd, b: Dd) -> (Dd, i128) {
    let p = a.mul(b);
    if p.hi >= 2.0 {
        (p.scale(0.5), 1)
    } else {
        (p, 0)
    }
}

/// m^N by the iterated product (Kornerup et al., Algorithm 5): returns V
/// and c with V·2ᶜ = m^N·(1 + α), V in [1, 2·(1 + 2⁻⁵⁰)). The base m is a
/// normalized double-double in [1, 2): (m, 0) for `pown`, and the exact
/// 1 + x for `compoundn`. Theorem 3's induction needs only that each
/// product's operands are normalized, which the first operand is by
/// precondition and every product is by construction.
pub(super) const fn iterate(m: Dd, n: u64) -> (Dd, i128) {
    let mut u = m;
    let mut cu: i128 = 0;
    let mut h = Dd::from_f64(1.0);
    let mut ch: i128 = 0;
    let mut have_h = false;
    let mut i = n;
    while i > 1 {
        if i & 1 == 1 {
            if have_h {
                let (p, c) = mul_rescaled(h, u);
                h = p;
                ch += cu + c;
            } else {
                h = u;
                ch = cu;
                have_h = true;
            }
        }
        let (p, c) = mul_rescaled(u, u);
        u = p;
        cu = 2 * cu + c;
        i >>= 1;
    }
    if have_h {
        let (p, c) = mul_rescaled(h, u);
        (p, ch + cu + c)
    } else {
        (u, cu)
    }
}

/// Moves v into [1, 2) by exact powers of two, adjusting t: a value just
/// below 1 (head 1, negative tail) doubles, and one at or above 2 halves.
const fn normalize(v: Dd, t: i128) -> (Dd, i128) {
    let (mut v, mut t) = (v, t);
    if v.hi < 1.0 || (v.hi == 1.0 && v.lo < 0.0) {
        v = v.scale(2.0);
        t -= 1;
    }
    if v.hi > 2.0 || (v.hi == 2.0 && v.lo >= 0.0) {
        v = v.scale(0.5);
        t += 1;
    }
    (v, t)
}

/// The fast path's range decision for a value v·2ᵀ with v in [1, 2) and
/// relative error at most `rel` (below 2⁻³⁹): +∞ when every value it
/// covers overflows, 0 when every value underflows to 0, `None` otherwise.
const fn out_of_range(t: i128, rel: f64) -> Option<f64> {
    if t >= 1025 || (t == 1024 && rel <= OVF_REL) {
        Some(f64::INFINITY)
    } else if t < -1076 {
        Some(0.0)
    } else {
        None
    }
}

/// The fast path (module docs): |x|ⁿ when the double-double decides it,
/// `None` for the accurate path. m = M·2^(1−b) in [1, 2), e the binary exponent
/// of |x|.
const fn fast(m_odd: u64, b: u32, e: i128, n_abs: u64, recip: bool) -> Option<f64> {
    let m = m_odd as f64 * f64::from_bits((1024 - b as u64) << 52);
    fast_from(Dd::from_f64(m), e, n_abs, recip)
}

/// The fast path on a base m·2ᵉ with m a normalized double-double in
/// [1, 2] and value in (1, 2): (m·2ᵉ)ⁿ when the double-double decides it,
/// `None` for the accurate path. The bound, the test, and the range decisions
/// are the module docs' for every such base.
pub(super) const fn fast_from(m: Dd, e: i128, n_abs: u64, recip: bool) -> Option<f64> {
    let (v, c) = iterate(m, n_abs);
    let t = c + n_abs as i128 * e;
    let (v, t) = if recip {
        (Dd::from_f64(1.0).div(v), -t)
    } else {
        (v, t)
    };
    let (v, t) = normalize(v, t);
    let rel = (n_abs as f64 * ETA + if recip { DIV } else { 0.0 }) * INFLATE;
    if let Some(r) = out_of_range(t, rel) {
        return Some(r);
    }
    // T ≥ 1024 here implies a bound above `OVF_REL`, so N > `N_FAST`.
    if t <= -1023 || n_abs > N_FAST {
        return None;
    }
    match round_dd(v, rel) {
        Some(sig) => Some(sig * f64::from_bits(((t + 1023) as u64) << 52)),
        None => None,
    }
}

// ===========================================================================
// Accurate path
// ===========================================================================

/// The accurate path (module docs) for |x| = M·2^E′, M odd and greater than
/// 1: exact where the power fits the engine, truncating beyond.
#[inline(never)]
pub(super) const fn accurate(m: u64, e_unit: i128, n_abs: u64, recip: bool) -> (f64, Route) {
    let (p, s, inexact) = engine::power(m, n_abs, width(recip));
    finish_power(&p, n_abs as i128 * e_unit + s, inexact, recip)
}

/// The engine's truncation width: W⁺ for n > 0, W⁻ for n < 0.
pub(super) const fn width(recip: bool) -> u64 {
    if recip { W_NEG } else { W_POS }
}

/// The rounding of the accurate path's result from the engine's power P with
/// P·2ˢ = Bᴺ·(1 + α) for the base's odd integer B: Bᴺ·2ˢ for n > 0, its
/// reciprocal for n < 0, with α = 0 exactly when `inexact` is false.
pub(super) const fn finish_power(p: &Big, s: i128, inexact: bool, recip: bool) -> (f64, Route) {
    if recip {
        let (q, k, rem) = engine::div_pow2(p);
        // xⁿ = 1/(P·2ˢ) = (2ᴷ/P)·2^(−K−s), the quotient rounded once from
        // its remainder.
        let v = finish(q, -(k as i128) - s, rem);
        (v, route_of(inexact))
    } else {
        let (w, sw, sticky) = p.top64();
        // A truncated P is below Bᴺ, so the true value lies above the
        // window: the sticky bit is set.
        let v = finish(w, s + sw as i128, sticky || inexact);
        (v, route_of(inexact))
    }
}

const fn route_of(inexact: bool) -> Route {
    if inexact {
        Route::Truncated
    } else {
        Route::Exact
    }
}

/// The correct rounding of sig·2^exp, plus a positive amount below one
/// unit of `sig` when `sticky` is set; sig ≥ 1. Exponents past either end
/// of the format are settled before the one rounding.
const fn finish(sig: u64, exp: i128, sticky: bool) -> f64 {
    let top = exp + sig.ilog2() as i128;
    if top >= 1024 {
        f64::INFINITY
    } else if top < -1076 {
        0.0
    } else {
        round_parts(sig as u128, exp as i64, sticky)
    }
}

#[cfg(test)]
mod tests {
    use super::super::pown_tables::POWN_REFERENCE;
    use super::{
        Dd, Route, accurate, fast, neg_pow2, normalize, odd_significand, out_of_range, pown,
        pown_routed,
    };

    /// The accurate path alone on |x|ⁿ, with the sign of `pown`.
    fn accurate_alone(x: f64, n: i64) -> (f64, Route) {
        let bits = x.to_bits();
        let (m, e_unit) = odd_significand(bits & !(1 << 63));
        assert!(m > 1, "the accurate path needs M > 1");
        let (v, route) = accurate(m, e_unit, n.unsigned_abs(), n < 0);
        let negate = bits >> 63 == 1 && n.unsigned_abs() & 1 == 1;
        (if negate { -v } else { v }, route)
    }

    /// The fast path alone, unsigned, or `None` when it declines.
    fn fast_alone(x: f64, n: i64) -> Option<f64> {
        let (m, e_unit) = odd_significand(x.to_bits() & !(1 << 63));
        let b = 64 - m.leading_zeros();
        fast(m, b, e_unit + i128::from(b) - 1, n.unsigned_abs(), n < 0)
    }

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        /// A pair (x, n) whose result is finite and nonzero: n drawn over
        /// four magnitude bands, x's exponent chosen so that n·E stays
        /// inside the format.
        fn pair(&mut self) -> (f64, i64) {
            let r = self.next();
            let n_abs: i64 = match r % 4 {
                0 => 3 + (self.next() % 36) as i64,
                1 => 39 + (self.next() % 1000) as i64,
                2 => 1036 + (self.next() % 1_000_000) as i64,
                _ => 2 + (self.next() % 2000) as i64,
            };
            let n = if self.next() & 1 == 1 { -n_abs } else { n_abs };
            let span = 2000 / n_abs;
            let e = if span == 0 {
                0
            } else {
                (self.next() % (2 * span as u64 + 1)) as i64 - span
            };
            let frac = self.next() >> 12;
            let x = f64::from_bits(((e + 1023) as u64) << 52 | frac);
            (if self.next() & 1 == 1 { -x } else { x }, n)
        }
    }

    #[test]
    fn pown_reference_values_hold_on_every_path() {
        for &(xb, n, want) in &POWN_REFERENCE {
            let x = f64::from_bits(xb);
            for sx in [x, -x] {
                let w = if sx < 0.0 && n & 1 == 1 {
                    want | 1 << 63
                } else {
                    want
                };
                assert_eq!(pown(sx, n).to_bits(), w, "pown({xb:#018x}, {n})");
                let (v, route) = accurate_alone(sx, n);
                assert_eq!(v.to_bits(), w, "accurate path alone, ({xb:#018x}, {n})");
                assert!(route == Route::Exact || route == Route::Truncated);
            }
        }
    }

    #[test]
    fn pown_fast_path_agrees_with_the_accurate_path() {
        let mut rng = Rng(0x5eed);
        let mut accepted = 0;
        for _ in 0..20_000 {
            let (x, n) = rng.pair();
            if let Some(v) = fast_alone(x, n) {
                accepted += 1;
                let (s, _) = accurate_alone(x.abs(), n);
                assert_eq!(v.to_bits(), s.to_bits(), "pown({:#018x}, {n})", x.to_bits());
            }
        }
        assert!(accepted > 15_000, "the fast path accepted only {accepted}");
    }

    #[test]
    fn pown_decline_fraction_is_small() {
        // Over 65,536 seeded pairs with finite nonzero results, the share
        // that reaches the accurate path. Subnormal results are skipped, so the
        // share is the rounding test's declines plus the results at the
        // bottom binades, which the fast path leaves to the accurate path.
        let mut rng = Rng(0xdec1);
        let mut accurate_count = 0;
        let mut counted = 0;
        while counted < 65_536 {
            let (x, n) = rng.pair();
            let (v, route) = pown_routed(x, n);
            if !v.is_finite() || v == 0.0 || v.abs() < f64::MIN_POSITIVE {
                continue;
            }
            counted += 1;
            if matches!(route, Route::Exact | Route::Truncated) {
                accurate_count += 1;
            }
        }
        // The bound is near N·2⁻¹⁰³, so a decline needs the value within
        // that of a midpoint: about 2⁻³⁰ per input for the largest N drawn.
        assert!(accurate_count <= 4, "{accurate_count} of 65,536 declined");
    }

    #[test]
    fn pown_results_at_the_subnormal_edge_take_the_accurate_path() {
        // Results in (0, 2⁻¹⁰²¹), on both sides of the smallest normal: the
        // fast path must leave the bottom binades to the accurate path, which
        // rounds at the result's own precision. x is drawn from the binade
        // that puts xⁿ within n binades of 2⁻¹⁰²³, and every result that
        // lands in the band must equal the accurate path's alone.
        let mut rng = Rng(0x5ab0);
        let mut hits = 0;
        for _ in 0..8000 {
            let n = 3 + (rng.next() % 18) as i64;
            // ⌊(−1023 − n/2)/n⌋ for a negative numerator and n > 0.
            let e = (-1023 - n / 2 - (n - 1)) / n;
            let x = f64::from_bits((((e + 1023) as u64) << 52) | (rng.next() >> 12));
            // The band is decided by the accurate path's value, so that a wrong
            // result from the fast path can't drop a pair out of it.
            let (s, _) = accurate_alone(x, n);
            let a = s.abs();
            if !(a > 0.0 && a < 2.0 * f64::MIN_POSITIVE) {
                continue;
            }
            hits += 1;
            let (v, _) = pown_routed(x, n);
            assert_eq!(v.to_bits(), s.to_bits(), "pown({:#018x}, {n})", x.to_bits());
        }
        assert!(hits > 500, "only {hits} results in the band");
    }

    #[test]
    fn pown_exact_regime_reaches_its_stated_edges() {
        // b = 53 at its largest M, 2⁵³ − 1, whose powers have exactly 53·N
        // bits: n ≤ 38 and n ≥ −37 exact, one step further truncated.
        let x53 = f64::from_bits(0x3FFF_FFFF_FFFF_FFFF);
        assert_eq!(accurate_alone(x53, 38).1, Route::Exact);
        assert_eq!(accurate_alone(x53, 39).1, Route::Truncated);
        assert_eq!(accurate_alone(x53, -37).1, Route::Exact);
        assert_eq!(accurate_alone(x53, -38).1, Route::Truncated);
        // b = 2 (M = 3): b·N ≤ 2,048 and b·N ≤ 1,994 put the stated reach at
        // n ≤ 1,024 and n ≥ −997; 3ᴺ has ⌊N·log₂3⌋ + 1 bits, so the power
        // in fact stays exact to n = 1,292 and n = −1,258.
        assert_eq!(accurate_alone(3.0, 1024).1, Route::Exact);
        assert_eq!(accurate_alone(3.0, 1292).1, Route::Exact);
        assert_eq!(accurate_alone(3.0, 1293).1, Route::Truncated);
        assert_eq!(accurate_alone(3.0, -997).1, Route::Exact);
        assert_eq!(accurate_alone(3.0, -1258).1, Route::Exact);
        assert_eq!(accurate_alone(3.0, -1259).1, Route::Truncated);
    }

    #[test]
    fn pown_ieee_steps_take_one_operation() {
        // Values are equal by uniqueness whichever path runs, so the route
        // is what this checks.
        for x in [1.5, -3.0e-200, 7.0e150, 0.1] {
            assert_eq!(pown_routed(x, 1), (x, Route::Ieee));
            assert_eq!(pown_routed(x, 2), (x * x, Route::Ieee));
            assert_eq!(pown_routed(x, -1), (1.0 / x, Route::Ieee));
        }
    }

    #[test]
    fn pown_accurate_path_decides_the_ties_exactly() {
        // 3³⁴ is a 54-bit odd integer: a midpoint, rounded to even (down).
        let t = 3_u64.pow(34);
        let (v, route) = accurate_alone(3.0, 34);
        assert_eq!(route, Route::Exact);
        assert_eq!(v, (t - 1) as f64, "3^34 ties to even");
        // (3·2⁻²¹⁵)⁵ = 243·2⁻¹⁰⁷⁵ and (3·2⁻⁴³)²⁵ = 3²⁵·2⁻¹⁰⁷⁵: midpoints of
        // the subnormal grid. 243/2 = 121.5 rounds to 122; 3²⁵ is
        // 847,288,609,443, so 3²⁵/2 rounds to the even 423,644,304,722.
        let x = 3.0 * f64::from_bits((1023 - 215) << 52);
        assert_eq!(accurate_alone(x, 5).0.to_bits(), 122);
        let x = 3.0 * f64::from_bits((1023 - 43) << 52);
        assert_eq!(accurate_alone(x, 25).0.to_bits(), 423_644_304_722);
    }

    /// The overflow decision at T = 1024 needs a bound within 2⁻⁵⁵. A
    /// synthetic double-double 1 at T = 1024 with bound 2⁻⁴¹ covers values
    /// down to 2¹⁰²⁴·(1 − 2⁻⁴¹), below the overflow threshold, whose correct
    /// result is the largest finite double, so it must not be decided.
    #[test]
    fn pown_overflow_at_t_1024_needs_a_tight_bound() {
        let (v, t) = normalize(Dd::from_f64(1.0), 1024);
        assert_eq!((v.hi, v.lo, t), (1.0, 0.0, 1024));
        assert_eq!(out_of_range(t, neg_pow2(41)), None);
        assert_eq!(out_of_range(t, neg_pow2(55) * 2.0), None);
        assert_eq!(out_of_range(t, neg_pow2(55)), Some(f64::INFINITY));
        assert_eq!(out_of_range(t, neg_pow2(60)), Some(f64::INFINITY));
        assert_eq!(out_of_range(1025, neg_pow2(39)), Some(f64::INFINITY));
        assert_eq!(out_of_range(1023, neg_pow2(60)), None);
        assert_eq!(out_of_range(-1077, neg_pow2(39)), Some(0.0));
        assert_eq!(out_of_range(-1076, neg_pow2(39)), None);
    }
}
