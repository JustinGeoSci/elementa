// src/algebraic/powers/compoundn.rs

//! The compound interest function (1 + x)ⁿ, in the `empirical` tier:
//! correctly rounded on every known hard case and proven correctly rounded
//! over the regimes listed under "What is proven"; elsewhere the claim is
//! an estimate, never a proof.
//!
//! # Specification
//!
//! IEEE 754-2019 section 9.2 (the compound operation, Table 9.1, p. 59) and
//! N3220 section 7.12.7.2 with F.10.4.2 for the special values:
//!
//! | x | n | Result |
//! |---|---|---|
//! | x ≥ −1, or NaN | 0 | 1 |
//! | x < −1, −∞ included | any | the canonical NaN |
//! | NaN | n ≠ 0 | the canonical NaN |
//! | −1 | n < 0 | +∞ |
//! | −1 | n > 0 | +0 |
//! | +∞ | n > 0 | +∞ |
//! | +∞ | n < 0 | +0 |
//! | ±0 | any | 1 |
//!
//! On the domain x ≥ −1 the base 1 + x is at least 0, so every result is
//! +0, positive, or +∞; there is no sign rule.
//!
//! # Regimes, in evaluation order
//!
//! Write N = |n|.
//!
//! 1. **Special values** (the table above).
//! 2. **n = 1:** the one IEEE addition 1 + x, correctly rounded, ties
//!    included.
//! 3. **The tiny rule:** if N·|x| ≤ 2⁻⁵⁴, the result is 1 (below).
//! 4. **1 + x a double:** the error-free sum gives s + t = 1 + x exactly
//!    (Handbook of Floating-Point Arithmetic, Muller et al., 2010,
//!    Algorithm 4.4, p. 130). When t = 0, the result is `pown(s, n)`, bit
//!    for bit.
//! 5. **Coarse range** on the exact base (below).
//! 6. **Fast path** on the double-double s + t; an accepted result is final.
//! 7. **Accurate path** on the exact base, with the 2,048-bit engine, exact
//!    where the power fits and truncating beyond.
//!
//! # The tiny rule
//!
//! For x ≥ −1, x ≠ 0, and N ≥ 2 with N·|x| ≤ 2⁻⁵⁴, (1 + x)ⁿ lies in
//! [1 − 2⁻⁵⁴, 1 + 2⁻⁵³), the interval of values that round to 1:
//! - n > 0, x > 0: 1 < (1 + x)ᴺ ≤ e^(Nx) ≤ e^(2⁻⁵⁴) < 1 + 2⁻⁵³, from
//!   1 + x ≤ eˣ.
//! - n > 0, x < 0: 1 > (1 + x)ᴺ ≥ 1 + Nx ≥ 1 − 2⁻⁵⁴, by Bernoulli's
//!   inequality.
//! - n < 0, x > 0: 1 > (1 + x)^(−N) ≥ 1 − Nx ≥ 1 − 2⁻⁵⁴, by Bernoulli's
//!   inequality for the exponent −N.
//! - n < 0, x < 0: 1 < (1 + x)^(−N) ≤ 1/(1 − N·|x|) ≤ 1 + 2⁻⁵⁴ + 2⁻¹⁰⁷,
//!   by Bernoulli's inequality for (1 + x)ᴺ.
//!
//! The doubles beside 1 are 1 − 2⁻⁵³ and 1 + 2⁻⁵², with midpoints
//! 1 − 2⁻⁵⁴ and 1 + 2⁻⁵³. A value at 1 − 2⁻⁵⁴ is a tie and rounds to the
//! even 1. So the result is 1 in every case. The test is exact: |x|'s
//! significand times N, compared with a power of two in `u128`; no product
//! is rounded. It takes every |x| below 2⁻¹¹⁷ for every N < 2⁶³, so past it
//! |x| ≥ 2⁻¹¹⁷ and the exact base has at most 169 bits below the binary point.
//!
//! # The exact base
//!
//! Past the first four regimes, 1 + x is not a double. Write
//! |x| = M·2^E′ with M odd. Then 1 + x = U·2^F with U odd:
//! - E′ > 0 (x ≥ 2): U = 1 + M·2^E′, F = 0;
//! - E′ < 0, x > 0: U = 2^(−E′) + M, F = E′;
//! - E′ < 0, x < 0: U = 2^(−E′) − M, F = E′.
//!
//! E′ = 0 makes x an odd integer below 2⁵³, so 1 + x is a double and never
//! reaches this point. U is odd in every case, and U > 1, since a power of
//! two would be a double. Its bit length b is at least 54 (1 + x is not a
//! double) and at most 1,024 (U < 2¹⁰²⁴ + 1). The binary exponent is
//! E = F + b − 1, with 2^E < 1 + x < 2^(E+1) strictly.
//!
//! The exponent comes from U, never from s alone: when s is a power of two
//! and t < 0, 1 + x lies below s.
//!
//! # Coarse range, fast path, and accurate path
//!
//! These are `pown`'s, applied to the base 1 + x = U·2^F:
//! - **Coarse range:** for n > 0, N·E ≥ 1024 overflows and
//!   N·(E + 1) ≤ −1075 underflows to 0; for n < 0, the same with E and
//!   E + 1 exchanged. The bounds are strict, so no boundary case reaches
//!   them.
//! - **Fast path:** the iterated product of Kornerup, Lauter, Lefèvre,
//!   Louvet, and Muller (Computing Correctly Rounded Integer Powers in
//!   Floating-Point Arithmetic, ACM TOMS 37(1), 2010, Algorithm 5, p. 4:9)
//!   starts from (s·2⁻ᴱ, t·2⁻ᴱ), scaled exactly, which is normalized since
//!   the error-free sum returns |t| ≤ ulp(s)/2. The double-double
//!   multiplication's bound η = 7·2⁻¹⁰⁶, derived for `Dd::mul`, assumes
//!   only that each operand is normalized (its low part at most 2⁻⁵³ of
//!   its head), whatever that low part is, so the induction of their Theorem 3
//!   (p. 4:9) gives `pown`'s bound unchanged, and `pown`'s test, range
//!   decisions, and limit N ≤ 2⁴² apply as they stand. Every value in the
//!   iteration has its head in [1, 2], so a low part that falls below
//!   2⁻¹⁰²² adds an absolute error of at most 2⁻¹⁰⁷⁵, far below the
//!   multiplication's per-operation bound of u²·|head·head| ≥ 2⁻¹⁰⁶. That
//!   happens only at E = 1023, where t = ±1 gives a low part of ±2⁻¹⁰²³;
//!   there every n other than ±1 is decided by the coarse range, and
//!   n = −1 gives a subnormal result, which the fast path never accepts.
//! - **Accurate path:** U raised to N by the engine, exact when U^N fits
//!   (b·N ≤ 2,048 for n > 0, b·N ≤ 1,994 for n < 0) and truncating beyond,
//!   with `pown`'s width, rounding, and error: below 2⁻¹⁹⁸³ for n > 0 and
//!   below 2⁻¹⁹²⁸ for n < 0, since the base is exact and every bound counts
//!   from the products. Since b ≥ 54, the exact regime reaches at most
//!   N = 37 for n > 0 and N = 36 for n < 0.
//!
//! No tie and no exact result exists here for N ≥ 2: Uᴺ is odd with more
//! than 54 bits, so it is neither a double nor a midpoint, and for n < 0,
//! (1 + x)ⁿ is not dyadic. A tie needs n = 1, which regime 2 rounds by
//! IEEE's own rule.
//!
//! # The correct-rounding claim
//!
//! **What is proven.**
//! - The special values, n = 0, and n = 1.
//! - The tiny rule: every input with N·|x| ≤ 2⁻⁵⁴.
//! - Every input where 1 + x is a double: the result is `pown(1 + x, n)`
//!   bit for bit, so every regime proven for `pown` holds. That covers
//!   powers of two, n = 2 and n = −1 by one operation, the exact regime in the bit length of
//!   1 + x's odd significand, and every n from 3 to 1,035 at any result
//!   precision. 1 + x is a double for every x in [−1, −0.5], every integer
//!   x below 2⁵³, every x that is a multiple of 2⁻⁵² below 1, and more.
//! - Every input the coarse range or the fast path decides.
//! - Where 1 + x is not a double, the exact regime: b·N ≤ 2,048 for n > 0,
//!   or b·N ≤ 1,994 for n < 0, at any result precision, subnormal and
//!   overflow included.
//!
//! **The estimate.** Elsewhere, which in practice means 1 + x not a double
//! and N past a few tens, the claim rests on an assumption: past the
//! rounding bit, the bits of (1 + x)ⁿ behave like random bits. There are at
//! most 2¹²⁸ inputs, and the accurate path's error, below 2⁻¹⁹²⁸ relative,
//! resolves at least 1,874 bits past the rounding bit, so about
//! 2^(128 − 1874) = 2⁻¹⁷⁴⁶ inputs are expected to be misrounded. This is an
//! estimate, never a proof.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    reason = "exponents within ±2⁷⁵ in i128 and bit lengths below 2¹¹, every site argued; the tests' integer-to-double casts are exact or deliberately rounded"
)]
#![allow(
    clippy::many_single_char_names,
    reason = "x, n, s, t, u, f, b, and e are the derivations' own symbols"
)]
#![allow(
    clippy::float_cmp,
    reason = "the special values and the error-free sum's residual are compared exactly"
)]

use super::engine::{self, Big};
use super::pown::{coarse_range, fast_from, finish_power, odd_significand, pown, width};
use crate::arith::dd::Dd;
use crate::arith::eft::two_sum;

/// The canonical quiet NaN.
const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

/// Which regime decided a result, for the self-checks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Route {
    /// A special value.
    Special,
    /// The one IEEE addition (n = 1).
    Ieee,
    /// The tiny rule.
    Tiny,
    /// 1 + x is a double: `pown`.
    Pown,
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
// compoundn
// ===========================================================================

/// (1 + x)ⁿ for an integer n, rounded to nearest, ties to even, with 1 + x
/// never rounded.
///
/// Correctly rounded on every known hard case. Correct rounding is proven
/// for n = 0 and n = 1; for every input with |n|·|x| ≤ 2⁻⁵⁴ (the result is
/// then 1); for every x where 1 + x is a double, where the result is
/// [`pown`](super::pown::pown)`(1 + x, n)` bit for bit and every regime
/// proven for that function holds, every n from 3 to 1,035 included; where
/// 1 + x is not a double, wherever the exact power fits the 2,048-bit
/// integer engine (b·|n| ≤ 2,048 for n > 0 and b·|n| ≤ 1,994 for n < 0,
/// with b the bit length of 1 + x's odd significand); and for every result
/// the fast double-double path accepts. Elsewhere the chance that any input
/// is misrounded is estimated near 2⁻¹⁷⁴⁶, on the assumption that the bits
/// of the exact result past the rounding bit behave like random bits. That
/// figure is an estimate, not a proof. The special values follow N3220
/// F.10.4.2: `compoundn(x, 0)` is 1 for x ≥ −1 and for NaN, and x < −1 gives
/// the canonical NaN for every n.
#[doc(alias = "compound")]
#[must_use]
pub const fn compoundn(x: f64, n: i64) -> f64 {
    compoundn_routed(x, n).0
}

/// [`compoundn`] with the regime that decided it.
pub(super) const fn compoundn_routed(x: f64, n: i64) -> (f64, Route) {
    if let Some(v) = special(x, n) {
        return (v, Route::Special);
    }
    // x is finite, x > −1, x ≠ 0, and n ≠ 0 from here on.
    if n == 1 {
        return (1.0 + x, Route::Ieee);
    }
    let n_abs = n.unsigned_abs();
    if tiny(x, n_abs) {
        return (1.0, Route::Tiny);
    }
    let (s, t) = two_sum(1.0, x);
    if t == 0.0 {
        return (pown(s, n), Route::Pown);
    }
    inexact_base(x, s, t, n_abs, n < 0)
}

/// The special-value rows (module docs), or `None` for finite x with
/// −1 < x, x ≠ 0, and n ≠ 0.
const fn special(x: f64, n: i64) -> Option<f64> {
    let nan = f64::from_bits(CANONICAL_NAN);
    if x.is_nan() {
        return Some(if n == 0 { 1.0 } else { nan });
    }
    if x < -1.0 {
        return Some(nan);
    }
    if n == 0 || x == 0.0 {
        return Some(1.0);
    }
    if x == -1.0 {
        return Some(if n < 0 { f64::INFINITY } else { 0.0 });
    }
    if x == f64::INFINITY {
        return Some(if n > 0 { f64::INFINITY } else { 0.0 });
    }
    None
}

/// The tiny rule's test (module docs): whether N·|x| ≤ 2⁻⁵⁴, exactly, for
/// finite nonzero x and N ≥ 1. With |x| = S·2^E″ for its full significand
/// S < 2⁵³, the test is N·S ≤ 2^(−54−E″): false when the exponent is
/// negative (N·S ≥ 1), true when it is at least 116 (N·S < 2⁶³·2⁵³), and
/// otherwise one comparison in `u128`.
pub(super) const fn tiny(x: f64, n_abs: u64) -> bool {
    let abs = x.to_bits() & !(1 << 63);
    let field = abs >> 52;
    let frac = abs & ((1 << 52) - 1);
    let (sig, e) = if field == 0 {
        (frac, -1074_i64)
    } else {
        (frac | 1 << 52, field as i64 - 1075)
    };
    let k = -54 - e;
    if k < 0 {
        false
    } else if k >= 116 {
        true
    } else {
        (n_abs as u128) * (sig as u128) <= 1_u128 << k
    }
}

/// The shape of the exact base 1 + x = U·2^F (module docs): F and the bit
/// length b of U, from x's odd significand alone, for x finite with
/// −1 < x, x ≠ 0, and 1 + x not a double.
pub(super) const fn base_shape(x: f64) -> (i128, u64) {
    let (m, e) = odd_significand(x.to_bits() & !(1 << 63));
    let bm = 64 - m.leading_zeros() as u64;
    if e > 0 {
        // U = 1 + M·2^E′: the 1 sits below M's lowest bit, so no carry.
        (0, bm + e as u64)
    } else {
        let k = (-e) as u64;
        if x < 0.0 {
            // |x| < 1/2 here (x ≤ −1/2 makes 1 + x a double), so
            // 2^(k−1) < 2ᵏ − M < 2ᵏ: k bits.
            (e, k)
        } else if bm <= k {
            // M < 2ᵏ: 2ᵏ < 2ᵏ + M < 2^(k+1).
            (e, k + 1)
        } else {
            // x ≥ 1 and so k ≤ 52: the sum fits in u128.
            let u = (1_u128 << k) + m as u128;
            (e, 128 - u.leading_zeros() as u64)
        }
    }
}

/// The exact base U with 1 + x = U·2^F, F from [`base_shape`], for the same
/// x. U has at most 1,024 bits, so every value fits the operand.
pub(super) const fn exact_base(x: f64) -> Big {
    let (m, e) = odd_significand(x.to_bits() & !(1 << 63));
    if e > 0 {
        let mut u = Big::from_u64(m).shl(e as u64);
        u.add_assign(&Big::from_u64(1));
        u
    } else {
        let mut u = Big::pow2((-e) as u64);
        if x < 0.0 {
            u.sub_assign(&Big::from_u64(m));
        } else {
            u.add_assign(&Big::from_u64(m));
        }
        u
    }
}

/// 2ᵏ for −1074 ≤ k ≤ 1023, exactly.
const fn pow2(k: i128) -> f64 {
    if k >= -1022 {
        f64::from_bits(((k + 1023) as u64) << 52)
    } else {
        f64::from_bits(1 << (k + 1074))
    }
}

/// (1 + x)ⁿ when 1 + x = s + t is not a double (module docs, regimes 5 to
/// 7), N ≥ 2 or n = −1.
const fn inexact_base(x: f64, s: f64, t: f64, n_abs: u64, recip: bool) -> (f64, Route) {
    let (f, b) = base_shape(x);
    let e = f + b as i128 - 1;
    let sn = if recip {
        -(n_abs as i128)
    } else {
        n_abs as i128
    };
    if let Some(v) = coarse_range(sn, e) {
        return (v, Route::Range);
    }
    // s·2⁻ᴱ and t·2⁻ᴱ are exact: s is within a factor of two of 2ᴱ, and t
    // is a multiple of 2^(E−1076) at least, so both scaled values are
    // representable (t·2⁻ᴱ is at least 2⁻¹⁰²³ in magnitude).
    let scale = pow2(-e);
    let m = Dd {
        hi: s * scale,
        lo: t * scale,
    };
    if let Some(v) = fast_from(m, e, n_abs, recip) {
        return (v, Route::Fast);
    }
    accurate(x, f, n_abs, recip)
}

/// The accurate path (module docs) on the exact base U·2^F: exact where the
/// power fits the engine, truncating beyond. U is built here, not in the
/// caller, so the fast path's frame doesn't carry it.
#[inline(never)]
pub(super) const fn accurate(x: f64, f: i128, n_abs: u64, recip: bool) -> (f64, Route) {
    let u = exact_base(x);
    let (p, s, inexact) = engine::power_big(&u, n_abs, width(recip));
    let (v, route) = finish_power(&p, n_abs as i128 * f + s, inexact, recip);
    (
        v,
        match route {
            super::pown::Route::Exact => Route::Exact,
            _ => Route::Truncated,
        },
    )
}

#[cfg(test)]
mod tests {
    use super::super::pown::pown;
    use super::{Big, Route, accurate, base_shape, compoundn_routed, exact_base, tiny};

    /// Knuth's error-free sum, written here so that the tests don't depend
    /// on the crate's copy, which the code under test uses.
    fn two_sum(a: f64, b: f64) -> (f64, f64) {
        let s = a + b;
        let bp = s - a;
        let ap = s - bp;
        (s, (a - ap) + (b - bp))
    }

    /// A small deterministic generator (xorshift64*).
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
        }

        /// An x with an inexact base: |x| in [2⁻⁶⁰, 2⁸) with a random
        /// 53-bit significand, either sign above −1/2.
        fn inexact_x(&mut self) -> f64 {
            loop {
                let e = (self.next() % 68) as i64 - 60;
                let sig = (self.next() >> 11) | 1 << 52;
                let mag = sig as f64 * f2(e - 52);
                let x = if self.next() & 1 == 1 && mag < 0.5 {
                    -mag
                } else {
                    mag
                };
                if two_sum(1.0, x).1 != 0.0 {
                    return x;
                }
            }
        }
    }

    /// 2ᵏ for |k| ≤ 1022, exactly.
    fn f2(k: i64) -> f64 {
        f64::from_bits(((k + 1023) as u64) << 52)
    }

    /// 2ᵏ as a double for |k| ≤ 1022.
    fn two_pow(k: i64) -> f64 {
        f2(k)
    }

    /// The exact test N·|x| ≤ 2⁻⁵⁴, written a second way: N·M·2^E′ with
    /// M odd, compared by shifting the product down.
    fn tiny_exact(x: f64, n: u64) -> bool {
        let (m, e) = super::odd_significand(x.to_bits() & !(1 << 63));
        let prod = u128::from(n) * u128::from(m);
        // prod·2^e ≤ 2⁻⁵⁴  ⇔  prod ≤ 2^(−54−e).
        let k = -54 - e;
        if k < 0 {
            false
        } else if k >= 127 {
            true
        } else {
            prod <= 1_u128 << k
        }
    }

    #[test]
    fn compoundn_tiny_rule_is_exact_at_its_edges() {
        for n in [2_u64, 3, 5, 7, 1 << 40, (1 << 62) + 1, u64::MAX >> 1] {
            // The largest x with N·x ≤ 2⁻⁵⁴ and its neighbors, both signs.
            let edge = two_pow(-54) / n as f64;
            let mut x = f64::from_bits(edge.to_bits() - 3);
            for _ in 0..7 {
                for sx in [x, -x] {
                    assert_eq!(tiny(sx, n), tiny_exact(sx, n), "x = {sx:e}, n = {n}");
                    if tiny(sx, n) {
                        // The rule's value, 1, is what the accurate path gives.
                        for recip in [false, true] {
                            let (f, _) = base_shape(sx);
                            assert_eq!(accurate(sx, f, n, recip).0, 1.0, "x = {sx:e}, n = {n}");
                        }
                    }
                }
                x = f64::from_bits(x.to_bits() + 1);
            }
        }
        // A product the float multiplication would round down onto the
        // edge, though the exact product is above it.
        let x = f64::from_bits((two_pow(-54) / 3.0).to_bits() + 1);
        assert!(!tiny(x, 3) && !tiny_exact(x, 3));
        assert!(
            3.0 * x <= two_pow(-54),
            "the float product must round onto the edge"
        );
    }

    #[test]
    fn compoundn_delegates_exactly_when_the_base_is_a_double() {
        let mut rng = Rng(0x0C0B_4D5E_0001);
        for _ in 0..4000 {
            let exact = rng.next() & 1 == 1;
            let x = if exact {
                // Multiples of 2⁻⁵² in (−1/2, 4), and x in [−1, −1/2].
                let k = (rng.next() % (1 << 54)) as i64 - (1 << 51);
                let x = k as f64 * two_pow(-52);
                if x == 0.0 { 0.25 } else { x }
            } else {
                rng.inexact_x()
            };
            let n = (rng.next() % 2000) as i64 - 1000;
            let (_, t) = two_sum(1.0, x);
            let (v, route) = compoundn_routed(x, n);
            match route {
                Route::Pown => {
                    assert_eq!(t, 0.0);
                    assert_eq!(v.to_bits(), pown(1.0 + x, n).to_bits());
                }
                Route::Range | Route::Fast | Route::Exact | Route::Truncated => {
                    assert_ne!(t, 0.0, "x = {x:e}, n = {n}");
                }
                Route::Special | Route::Ieee | Route::Tiny => {}
            }
            if t == 0.0 && n != 0 && n != 1 && !tiny(x, n.unsigned_abs()) {
                assert_eq!(route, Route::Pown, "x = {x:e}, n = {n}");
            }
        }
        assert_eq!(compoundn_routed(0.75, 1).1, Route::Ieee);
        assert_eq!(compoundn_routed(f2(-53), 1).1, Route::Ieee);
    }

    /// U·2^F against s + t, built independently from the two doubles.
    fn check_base(x: f64) {
        let (s, t) = two_sum(1.0, x);
        assert_ne!(t, 0.0, "x = {x:e}");
        let (f, b) = base_shape(x);
        let u = exact_base(x);
        assert_eq!(u.bit_len(), b, "x = {x:e}");
        assert!(b >= 54, "x = {x:e}");
        // s + t = U·2^F: scale both to integers at 2^F.
        let int_of = |v: f64| -> (Big, bool) {
            let (m, e) = super::odd_significand(v.to_bits() & !(1 << 63));
            let sh = e - f;
            assert!(sh >= 0, "x = {x:e}");
            (Big::from_u64(m).shl(sh as u64), v < 0.0)
        };
        let (mut sum, _) = int_of(s);
        let (ti, tneg) = int_of(t);
        if tneg {
            sum.sub_assign(&ti);
        } else {
            sum.add_assign(&ti);
        }
        assert_eq!(sum.cmp(&u), 0, "x = {x:e}");
    }

    #[test]
    fn compoundn_exact_base_is_one_plus_x() {
        let mut rng = Rng(0xBA5E_0002);
        for _ in 0..2000 {
            check_base(rng.inexact_x());
        }
        let cases = [
            f2(-55),
            -f2(-55),
            f2(-117) * 1.5,
            0.1,
            -0.3,
            1.0 + 3.0 * f2(-52),
            f2(53) + 2.0,
            f2(60) + f2(8),
            f64::MAX,
            f2(1023),
            f2(-1) - f2(-54),
        ];
        for x in cases {
            check_base(x);
        }
        // s a power of two with t < 0: the exponent is below s's.
        let x = f64::from_bits(f2(53).to_bits() - 1); // 2⁵³ − 1: exact base
        assert_eq!(two_sum(1.0, x).1, 0.0);
        let x = f64::from_bits(f2(54).to_bits() - 1); // 2⁵⁴ − 2
        let (s, t) = two_sum(1.0, x);
        assert_eq!((s, t), (f2(54), -1.0));
        let (f, b) = base_shape(x);
        assert_eq!(f + i128::from(b) - 1, 53);
    }

    #[test]
    fn compoundn_fast_path_agrees_with_the_accurate_path() {
        let mut rng = Rng(0xFA57_0003);
        let mut checked = 0;
        for _ in 0..3000 {
            let x = rng.inexact_x();
            let n = match rng.next() % 3 {
                0 => (rng.next() % 64) as i64 + 2,
                1 => -((rng.next() % 64) as i64) - 1,
                _ => {
                    ((rng.next() % (1 << 20)) as i64 + 2) * if rng.next() & 1 == 1 { 1 } else { -1 }
                }
            };
            let (v, route) = compoundn_routed(x, n);
            if route == Route::Fast {
                let (f, _) = base_shape(x);
                let (w, _) = accurate(x, f, n.unsigned_abs(), n < 0);
                assert_eq!(v.to_bits(), w.to_bits(), "x = {x:e}, n = {n}");
                checked += 1;
            }
        }
        assert!(checked > 2000, "only {checked} fast results");
    }

    #[test]
    fn compoundn_decline_fraction_is_small() {
        let mut rng = Rng(0xDEC1_0004);
        let (mut finite, mut declined) = (0, 0);
        while finite < 65536 {
            let x = rng.inexact_x();
            let n = (rng.next() % 4000) as i64 - 2000;
            let (v, route) = compoundn_routed(x, n);
            if v == 0.0 || v.is_infinite() || route == Route::Tiny || route == Route::Ieee {
                continue;
            }
            // Subnormal results never try the test; count normal ones only.
            if v < f64::MIN_POSITIVE {
                continue;
            }
            finite += 1;
            if matches!(route, Route::Exact | Route::Truncated) {
                declined += 1;
            }
        }
        assert!(declined <= 4, "{declined} of 65,536 declined");
    }

    #[test]
    fn compoundn_exact_regime_reaches_its_edges() {
        // b = 54: x = 3·2⁻⁵³ gives U = 2⁵³ + 3. b·N ≤ 2,048 holds to N = 37
        // and b·N ≤ 1,994 to N = 36, so both are exact; U^N in fact has
        // 53·N + 1 bits, which stays exact one step further for n > 0.
        let x = 3.0 * f2(-53);
        assert_eq!(base_shape(x), (-53, 54));
        let (f, _) = base_shape(x);
        assert_eq!(accurate(x, f, 37, false).1, Route::Exact);
        assert_eq!(accurate(x, f, 38, false).1, Route::Exact);
        assert_eq!(accurate(x, f, 39, false).1, Route::Truncated);
        assert_eq!(accurate(x, f, 36, true).1, Route::Exact);
        assert_eq!(accurate(x, f, 37, true).1, Route::Exact);
        assert_eq!(accurate(x, f, 38, true).1, Route::Truncated);
    }
}
