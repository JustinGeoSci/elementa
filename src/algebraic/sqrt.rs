// src/algebraic/sqrt.rs

//! Correctly rounded square root, computed with an exact integer square
//! root. A floating-point estimate speeds up finding that root but never
//! decides it (see "Finding q quickly" below).
//!
//! # The argument for correct rounding
//!
//! A positive finite input is decomposed exactly as x = M·2^e with
//! 2^52 ≤ M < 2^53 (`repr::normalize`; subnormals arrive in the same form
//! with e down to −1126). If e is odd, M is doubled and e decremented, so e
//! is even and 2^52 ≤ M < 2^54. Then N = M·2^54 satisfies
//! 2^106 ≤ N < 2^108, which fits in `u128`, and q = ⌊√N⌋ is exact by
//! `u128::isqrt`'s specification, with 2^53 ≤ q < 2^54: exactly the 53
//! result bits plus one guard bit.
//!
//! **The guard bit alone decides the rounding.** Write √N = q + f with
//! 0 ≤ f < 1. The value to round is √N / 2 = ⌊q/2⌋ + (g + f)/2, where
//! g = q & 1. If g = 0 the fraction is f/2 < 1/2: round down. If g = 1 the
//! fraction is (1 + f)/2 ≥ 1/2, with equality only if f = 0, that is,
//! N = q² with q odd.
//!
//! **Ties are impossible.** N = M·2^54 is divisible by 2^54. If N = q²,
//! then q² is even, so q is even, which contradicts q odd. So when g = 1 the
//! fraction is strictly above 1/2, rounding up is exactly round-to-nearest,
//! and the "even" part of round-to-nearest-even never applies.
//!
//! **No carry: sig = (q >> 1) + g < 2^53 always.** If e was even,
//! M < 2^53, so N < 2^107 and q ≤ ⌊2^53.5⌋, giving sig < 2^53. If e was
//! odd, M = 2M₀ is even and at most 2^54 − 2, so
//! N ≤ 2^108 − 2^55 < (2^54 − 1)², giving q ≤ 2^54 − 2 and sig ≤ 2^53 − 1
//! whether q is even or odd. The result never rounds up to the next power
//! of two, so the carry branch a naive rounding step would need is
//! unreachable and is not written.
//!
//! **The result is always normal.** sig ≥ 2^52 because q ≥ 2^53, and the
//! result exponent (e − 52)/2 (an exact integer, since e is even) ranges
//! from (−1126 − 52)/2 = −589 for √2^−1074 = 2^−537 up to (970 − 52)/2 =
//! 459 for √`MAX`, both far inside the normal exponent range [−1074, 971]
//! of a significand in [2^52, 2^53). Composition is therefore a bare
//! bit-field assembly with no subnormal or overflow path.
//!
//! The exponent check at x = 1: M = 2^52, e = −52, N = 2^106, q = 2^53,
//! sig = 2^52, exponent (e − 52)/2 = −52, and 2^52·2^−52 = 1.
//!
//! # Finding q quickly
//!
//! q is found by a floating-point estimate followed by exact integer
//! correction, and the estimate can affect only the running time:
//!
//! - **The estimate.** t = M·2^−52 is exact (M < 2^54, and M is even
//!   whenever it is at least 2^53, so it fits 53 bits), and t ∈ [1, 4).
//!   The line y = 1 − t/8 approximates 1/√t to within −12.5% and +8.9% on
//!   that interval. Four multiply-only Newton steps for the reciprocal
//!   square root, y ← y·(3/2 − t·y²/2), square the relative error each
//!   time, to about 10^−12; then r = t·y plus the coupled correction
//!   r ← r + (y/2)·(t − r²) squares it once more, down to the rounding
//!   error of the arithmetic, a few units of √t·2^53 = √N. Division is
//!   avoided because it is several times slower than multiplication, and
//!   the conversions go through `i64` (M < 2^54 fits), which compiles to
//!   single instructions where `u64` conversions need several. It uses
//!   only IEEE +, −, × and saturating `as` conversions, and every constant
//!   is a power of two or 3/2, so even the estimate is the same on every
//!   target, though nothing relies on that.
//! - **The correction.** The estimate is clamped to [2^53, 2^54 − 1], then
//!   moved down one unit at a time while q² > N (at most `DOWN_STEPS`
//!   times) and up while (q + 1)² ≤ N (at most `UP_STEPS` times), with
//!   every product in exact `u128` arithmetic: q + 1 < 2^54 + `UP_STEPS`,
//!   so (q + 1)² < 2^109.
//! - **The final test decides.** q² ≤ N < (q + 1)² defines ⌊√N⌋ uniquely.
//!   If it holds, q is the root. If not (the estimate was too far off for
//!   the step limits), the exact `u128::isqrt` computes it. So q is the exact root whatever the estimate returns, and
//!   a wrong estimate costs time and nothing else.
//!
//! The number of correction steps is **measured**, not proven: a library
//! self-check over every exponent range, perfect squares and their
//! neighbors, and radicands next to the rounding boundaries finds at most
//! two steps and no fallback, with the estimate landing both above and
//! below the root. The worst case is bounded either way: a fixed number of
//! multiplications plus one `isqrt`.
//!
//! The prelude reads bits only (the sign bit and exponent field decide
//! NaN, infinities, zeros, and negatives), so −0 is caught by its sign bit
//! as a zero, never as a negative number, and no float comparison can
//! quiet a signaling NaN on the way.

use crate::primitives::repr::{CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK, is_nan, normalize};

// ===========================================================================
// sqrt
// ===========================================================================

/// The square root, correctly rounded in round-to-nearest-even.
///
/// This is IEEE 754-2019 `squareRoot` (§5.4.1, p. 33): correctly rounded
/// for every positive finite input, `sqrt(±0)` is ±0 (the sign of −0 is
/// kept, per §6.3, p. 50), and `sqrt(+∞)` is +∞ (N3220 F.10.4.10,
/// p. 532). Any negative input, −∞ and negative subnormals included, is
/// invalid (IEEE §7.2(g), p. 52) and returns the canonical NaN, as does any
/// NaN input (the crate's canonical quiet NaN). C23's `sqrt` is
/// §7.12.7.10 (N3220, p. 259).
///
/// Ties cannot occur (see the module documentation), so the correctly
/// rounded result is decided by one guard bit from an exact integer square
/// root, and every nonzero finite result is a normal number.
#[inline]
#[must_use]
#[doc(alias = "squareRoot")]
pub const fn sqrt(x: f64) -> f64 {
    let bits = x.to_bits();
    if is_nan(bits) {
        return f64::from_bits(CANONICAL_NAN); // every NaN input is canonicalized
    }
    if bits & !SIGN_MASK == 0 {
        return x; // ±0 pass through with their sign (IEEE §5.4.1, §6.3)
    }
    if bits & SIGN_MASK != 0 {
        return f64::from_bits(CANONICAL_NAN); // negative, −∞ included
    }
    if bits == EXP_MASK {
        return x; // +∞
    }
    let (mant, exponent) = normalize(bits);
    // Make the exponent even: x = M·2^e with 2^52 ≤ M < 2^54 afterward.
    let (mant, exponent) = if exponent & 1 != 0 {
        (mant << 1, exponent - 1)
    } else {
        (mant, exponent)
    };
    let (root, _, _) = floor_root(mant); // exact ⌊√N⌋; 2^53 ≤ root < 2^54 (module docs)
    let sig = (root >> 1) + (root & 1); // guard-bit rounding; no tie, no carry
    let result_exponent = (exponent - 52) / 2; // exact: the exponent is even
    #[allow(clippy::cast_sign_loss)] // ≥ −589 + 1075, so the field is positive
    let field = (result_exponent + 1075) as u64;
    f64::from_bits((field << 52) | (sig & FRAC_MASK))
}

// ===========================================================================
// The exact integer root
// ===========================================================================

/// Newton steps for the reciprocal square root. From the starting line's
/// worst error (12.5%), three steps leave about 10^−6, too far for the
/// coupled correction to finish; four leave about 10^−12, which it does.
const RSQRT_STEPS: u32 = 4;

/// Fixed correction steps downward and upward. The measured estimate lands
/// at most two units above the root and one below; each limit adds one of
/// margin. Anything farther off goes to the `isqrt` fallback.
const DOWN_STEPS: u32 = 3;
const UP_STEPS: u32 = 2;

/// 2^−52, exactly.
const TWO_POW_M52: f64 = f64::from_bits(0x3CB0_0000_0000_0000);

/// 2^53, exactly.
const TWO_POW_53: f64 = f64::from_bits(0x4340_0000_0000_0000);

/// An estimate of 1/√t for t in [1, 4): the line 1 − t/8, within −12.5%
/// and +8.9% of 1/√t there, then `RSQRT_STEPS` multiply-only Newton steps
/// y ← y·(3/2 − t·y²/2), each squaring the relative error, to about
/// 10^−12. Every constant is a power of two or 3/2. `rsqrt` takes its
/// estimate from here too; for both callers an exact integer test decides
/// the result, so this value affects only the running time.
#[inline]
pub(super) const fn reciprocal_root_estimate(t: f64) -> f64 {
    let mut recip = 1.0 - 0.125 * t; // within -12.5%..+8.9% of 1/sqrt(t) on [1, 4)
    let mut i = 0;
    while i < RSQRT_STEPS {
        recip = recip * (1.5 - 0.5 * t * recip * recip);
        i += 1;
    }
    recip
}

/// q = ⌊√N⌋ for N = M·2^54, with 2^52 ≤ M < 2^54 (M even when at least
/// 2^53), so 2^53 ≤ q < 2^54. Also returns how many correction steps moved
/// q and whether the `isqrt` fallback ran, for the self-check; `sqrt` uses
/// only q. The module docs give the argument: the final test, or the
/// fallback, makes q exact whatever the estimate is.
///
/// Each correction step is the same exact test applied unconditionally
/// (q moves by 0 or 1), so the steps compile without branches: the
/// estimate's error falls on either side of the root at random, and a
/// branch per step would be mispredicted about half the time.
#[inline]
const fn floor_root(mant: u64) -> (u64, u32, bool) {
    let radicand = (mant as u128) << 54;
    #[allow(clippy::cast_possible_wrap, clippy::cast_precision_loss)] // exact: mant < 2^54
    let t = (mant as i64) as f64 * TWO_POW_M52;
    let recip = reciprocal_root_estimate(t);
    let mut root = t * recip;
    root = root + 0.5 * recip * (t - root * root); // the coupled step: the error squares once more
    // A saturating conversion, then a clamp into the root's range.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let mut q = (root * TWO_POW_53) as i64 as u64;
    if q < 1 << 53 {
        q = 1 << 53;
    } else if q > (1 << 54) - 1 {
        q = (1 << 54) - 1;
    }
    let start = q;
    let mut i = 0;
    while i < DOWN_STEPS {
        // Moves only while q > ⌊√N⌋ >= 2^53, so q never drops below 2^53.
        q -= ((q as u128) * (q as u128) > radicand) as u64;
        i += 1;
    }
    let mut i = 0;
    while i < UP_STEPS {
        q += (((q + 1) as u128) * ((q + 1) as u128) <= radicand) as u64;
        i += 1;
    }
    #[allow(clippy::cast_possible_truncation)] // at most DOWN_STEPS + UP_STEPS
    let steps = q.abs_diff(start) as u32;
    let exact =
        (q as u128) * (q as u128) <= radicand && radicand < ((q + 1) as u128) * ((q + 1) as u128);
    if exact {
        (q, steps, false)
    } else {
        #[allow(clippy::cast_possible_truncation)] // the root is below 2^54
        (radicand.isqrt() as u64, steps, true)
    }
}

#[cfg(test)]
mod tests {
    use super::{DOWN_STEPS, UP_STEPS, floor_root};

    /// The step count and fallback measurement over a fixed set of
    /// significands; returns the largest step count and the fallbacks.
    fn measure(mants: impl Iterator<Item = u64>) -> (u32, u32) {
        let (mut most, mut fallbacks) = (0, 0);
        for m in mants {
            let (q, steps, fell_back) = floor_root(m);
            let n = u128::from(m) << 54;
            assert!(
                u128::from(q) * u128::from(q) <= n && n < u128::from(q + 1) * u128::from(q + 1)
            );
            most = most.max(steps);
            fallbacks += u32::from(fell_back);
        }
        (most, fallbacks)
    }

    /// A fixed `SplitMix64` stream, so the measurement is reproducible.
    fn draws(seed: u64, count: usize) -> impl Iterator<Item = u64> {
        let mut state = seed;
        (0..count).map(move |_| {
            state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        })
    }

    #[test]
    fn sqrt_root_estimate_stays_within_the_step_limit() {
        // Both significand ranges (even and odd exponents), their ends,
        // random significands, perfect squares and their neighbors, and
        // radicands next to the half-integer roots where q changes.
        let ends = [1_u64 << 52, (1 << 53) - 1, 1 << 53, (1 << 54) - 2];
        let random = draws(0x5157_0001, 200_000).map(|d| {
            let m = (1 << 52) + d % (3 << 52);
            if m >= 1 << 53 { m & !1 } else { m }
        });
        let squares = draws(0x5157_0002, 50_000).flat_map(|d| {
            let s = (1_u64 << 26) + d % ((1 << 27) - (1 << 26)); // s^2 in [2^52, 2^54)
            let sq = s * s;
            [sq - 2, sq, sq + 2]
        });
        let near_half = draws(0x5157_0003, 50_000).flat_map(|d| {
            // (q + 1/2)^2 / 2^54 for a random 54-bit q, as M = round(...),
            // and its neighbors: the radicands closest to a root boundary.
            let q = u128::from((1_u64 << 53) + d % (1 << 53));
            let m = u64::try_from((4 * q * q + 4 * q + 1) >> 56).expect("below 2^54") & !1;
            [m.saturating_sub(2), m, m + 2]
        });
        let valid = |m: &u64| (1 << 52..1 << 54).contains(m) && (*m < 1 << 53 || m & 1 == 0);
        let all = ends
            .into_iter()
            .chain(random)
            .chain(squares)
            .chain(near_half)
            .filter(valid);
        let (most, fallbacks) = measure(all);
        assert!(
            most <= DOWN_STEPS.max(UP_STEPS) && fallbacks == 0,
            "most steps {most}, fallbacks {fallbacks}"
        );
        // The measured maximum the module docs state.
        assert!(
            most <= 2,
            "the estimate needed {most} steps; update the module docs"
        );
    }
}
