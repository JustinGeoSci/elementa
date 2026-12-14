// src/algebraic/cbrt.rs

//! The correctly rounded real cube root, for negative arguments too.
//!
//! # The argument for correct rounding
//!
//! The magnitude is decoded to |x| = M·2^e with 2^52 <= M < 2^53
//! (subnormals shifted up, so e runs from -1126 to 971), then raised to
//! N = M·2^s where s is 107, 108, or 109, chosen so s ≡ e (mod 3). That
//! puts N in [2^159, 2^162) and makes e - s an exact multiple of 3, so
//! ∛x = ∛N · 2^((e-s)/3) with no fractional exponent. The residue is
//! computed on the biased value e + 1128 (a nonnegative number, 1128 =
//! 3·376), so the remainder operator never sees a negative operand.
//!
//! q = ⌊∛N⌋ is found exactly (see "Finding q quickly" below), with the
//! invariant q³ ≤ N < (q + 1)³ checked in exact integer arithmetic: the
//! cube is formed as c² in a `u128` (c < 2^54 + 2, so c² < 2^109) times c,
//! in 192 bits. N >= 2^159 = (2^53)³ and
//! N < 2^162 give 2^53 <= q < 2^54: exactly 54 bits, 53 for the result and
//! one guard. The sticky flag is q³ ≠ N, which is exactly "∛N is not an
//! integer", so `round_parts` performs the one correct rounding. The guard
//! bit is the midpoint test: q's last bit is set exactly when ∛N lies at or
//! above the midpoint between the two 53-bit neighbors, so the comparisons
//! of q and q + 1 against N compare the cubes of the midpoints with N at a
//! common scale.
//!
//! # Finding q quickly
//!
//! q is found by a floating-point estimate followed by exact integer
//! correction, as `sqrt` does, and the estimate can affect only the running
//! time:
//!
//! - **The estimate.** t = M·2^(s−159) is exact (M < 2^53, and the factor is
//!   a power of two) and lies in [1, 8). The starting value for t^(−1/3)
//!   reads the bits of t as a rough logarithm: subtracting a third of their
//!   distance above the bits of 1.0 from the bits of 1.0 gives a value
//!   within 8.2% of t^(−1/3) (measured over [1, 8)). Four multiply-only
//!   Newton steps for the reciprocal cube root, y ← y + y·(1 − t·y³)/3,
//!   about square the relative error each time, to near the arithmetic's
//!   own rounding error; then r = t·y² and one coupled correction
//!   r ← r + (t − r³)·y²/3 squares it once more, leaving r within a few
//!   units of ∛t·2^53 = ∛N. No division is used; the one non-dyadic constant
//!   is 1/3 rounded to a double, written as the expression `1.0 / 3.0`,
//!   whose value IEEE 754 fixes and whose error only moves the estimate.
//! - **The correction.** The estimate is clamped to [2^53, 2^54 − 1], and
//!   the residual D = N − q³ is formed once, exactly (192-bit operands, an
//!   `i128` result when |D| < 2^127). Then q moves down one unit at a time
//!   while D < 0 (at most `DOWN_STEPS` times) and up while
//!   D >= (q + 1)³ − q³ (at most `UP_STEPS` times), D following exactly:
//!   (q + 1)³ − q³ = 3q(q + 1) + 1.
//! - **The final test decides.** q³ ≤ N < (q + 1)³, that is
//!   0 ≤ D < 3q(q + 1) + 1, defines ⌊∛N⌋ uniquely, and D ≠ 0 is the sticky
//!   flag.
//!   If it holds, q is the root. If not (the estimate was too far off for
//!   the step limits), the bitwise binary search below computes it, from
//!   bit 52 down to bit 0, keeping q³ ≤ N from the start because
//!   N >= 2^159 = (2^53)³. So q is the exact root whatever the estimate
//!   returns, and a wrong estimate costs time and nothing else.
//!
//! The number of correction steps is **measured**, not proven: a library
//! self-check over every exponent residue, binade, and subnormal finds the
//! estimate at most two units above the root and one below, with no
//! fallback. The worst case is bounded either way: a fixed number of
//! multiplications plus one binary search.
//!
//! # Why ties cannot occur
//!
//! A tie would need ∛N to be an odd 54-bit integer. But 2^107 divides N,
//! so N = q³ would force 2^36 to divide q, making q even. Whenever the
//! guard bit is set, then, q is odd, q³ ≠ N, and the sticky flag is set:
//! the guard bit alone decides the rounding, and `round_parts`' tie
//! branch is never reached from here. The code still passes the exact
//! sticky flag, so correctness does not rest on this argument; it only
//! explains why that branch is unreachable.
//!
//! # Range
//!
//! Results run from ∛(2^-1074) = 2^-358 up to ∛MAX < 2^342: always
//! normal, always finite, so `round_parts`' subnormal and overflow
//! branches are never reached either. Rounding up can carry q to 2^54
//! (`cbrt(2^54 - 2)` has q = 2^54 - 1 and rounds up to 2^18 at the next
//! binade), and `round_parts` handles that carry. The sign is attached
//! to the finished magnitude, so odd symmetry, `cbrt(-x) = -cbrt(x)`,
//! is exact bit for bit.

use crate::algebraic::u256::U256;
use crate::primitives::exact::round_parts;
use crate::primitives::repr::{CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK, is_nan};

/// The correctly rounded real cube root ∛x (N3220 §7.12.7.1, p. 256).
///
/// Correct rounding here is this library's own requirement: `cbrt` is not
/// among IEEE 754-2019's §9.2 recommended operations, so the standard
/// neither recommends nor defines it. Special values follow N3220
/// F.10.4.1 (p. 529): `cbrt(±0)` is ±0 and `cbrt(±∞)` is ±∞; any NaN
/// input gives the canonical NaN. Odd symmetry is exact:
/// `cbrt(-x) = -cbrt(x)`, bit for bit.
#[must_use]
pub const fn cbrt(x: f64) -> f64 {
    let xb = x.to_bits();
    if is_nan(xb) {
        return f64::from_bits(CANONICAL_NAN);
    }
    let mag = xb & !SIGN_MASK;
    if mag == 0 || mag == EXP_MASK {
        return x; // +-0 and +-inf pass through with their sign
    }
    let sign = xb & SIGN_MASK;
    let field = (mag & EXP_MASK) >> 52;
    let frac = mag & FRAC_MASK;
    // Normalized decode: |x| = M·2^e with 2^52 <= M < 2^53.
    let (sig, exp) = if field == 0 {
        let shift = 52 - frac.ilog2();
        #[allow(clippy::cast_lossless)] // u32 to i64, exact
        (frac << shift, -1074 - shift as i64)
    } else {
        #[allow(clippy::cast_possible_wrap)] // field <= 2046
        (frac | 1 << 52, field as i64 - 1075)
    };
    // s ≡ e (mod 3), computed on the nonnegative biased exponent.
    let raise: u32 = match (exp + 1128) % 3 {
        0 => 108,
        1 => 109,
        _ => 107,
    };
    let target = U256::from_u64_shl(sig, raise);
    let (root, sticky, _, _) = floor_cbrt(sig, raise, &target);
    #[allow(clippy::cast_lossless)] // u32 to i64, exact
    let magnitude = round_parts(root as u128, (exp - raise as i64) / 3, sticky);
    f64::from_bits(sign | magnitude.to_bits())
}

// ===========================================================================
// The exact integer root
// ===========================================================================

/// Newton steps for the reciprocal cube root. From the start's worst error
/// (8.2%), three steps leave about 10^−7, too far for the coupled
/// correction to finish; four leave about 10^−13, which it does.
const RCBRT_STEPS: u32 = 4;

/// Fixed correction steps downward and upward. The measured estimate lands
/// at most two units above the root and one below; each limit adds one of
/// margin. Anything farther off goes to the binary search.
const DOWN_STEPS: u32 = 3;
const UP_STEPS: u32 = 2;

/// The bits of 1.0, the anchor of the starting value.
const ONE_BITS: u64 = 0x3FF0_0000_0000_0000;

/// 1/3 rounded to nearest; only the estimate uses it.
const THIRD: f64 = 1.0 / 3.0;

/// 2^53, exactly.
const TWO_POW_53: f64 = f64::from_bits(0x4340_0000_0000_0000);

/// c³ exactly, for c < 2^55.
#[inline]
const fn cube(c: u64) -> U256 {
    U256::mul_u128_u64((c as u128) * (c as u128), c)
}

/// The starting candidate for q = ⌊∛N⌋, N = M·2^s with 2^52 <= M < 2^53 and
/// s in {107, 108, 109}: the estimate of the module docs, clamped to
/// [2^53, 2^54 − 1]. Its accuracy affects only the running time.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "t, y, r, q, i: the reduced radicand, the reciprocal root, the root, the candidate and the step"
)]
const fn estimate(sig: u64, raise: u32) -> u64 {
    // 2^(s − 159): 2^−52, 2^−51 or 2^−50, so t = M·2^(s − 159) is in [1, 8).
    let scale = f64::from_bits(((1023 + raise - 159) as u64) << 52);
    #[allow(clippy::cast_possible_wrap, clippy::cast_precision_loss)] // exact: sig < 2^53
    let t = (sig as i64) as f64 * scale;
    // t >= 1, so the subtraction cannot wrap; a third of the distance in
    // bits is a rough cube root of the ratio (module docs).
    let mut y = f64::from_bits(ONE_BITS - (t.to_bits() - ONE_BITS) / 3);
    let mut i = 0;
    while i < RCBRT_STEPS {
        // Grouped so the two products and y/3 are independent: a shorter
        // dependency chain than left-to-right, the same step.
        let t_y3 = (t * y) * (y * y);
        y = y + (y * THIRD) * (1.0 - t_y3);
        i += 1;
    }
    let y2 = y * y;
    let mut r = t * y2;
    r = r + (t - r * r * r) * (y2 * THIRD); // the coupled step
    // A saturating conversion, then a clamp into the root's range.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let q = (r * TWO_POW_53) as i64 as u64;
    if q < 1 << 53 {
        1 << 53
    } else if q > (1 << 54) - 1 {
        (1 << 54) - 1
    } else {
        q
    }
}

/// q = ⌊∛N⌋ for N = M·2^s (see [`estimate`]), and the sticky flag q³ ≠ N.
/// Also returns how many correction steps moved q and whether the binary
/// search ran, for the self-check; `cbrt` uses only q and the flag.
#[inline]
const fn floor_cbrt(sig: u64, raise: u32, target: &U256) -> (u64, bool, u32, bool) {
    correct_from(estimate(sig, raise), sig, raise, target)
}

/// The exact residual D = N − q³ as an `i128`, or `None` when |D| ≥ 2^127.
///
/// N = M·2^s and q³ are below 2^192, so each is held as a 64-bit high part
/// (bits 128 and up) and a 128-bit low part, formed exactly: M·2^s's low
/// part is the wrapping shift and its high part M >> (128 − s), exact since
/// s >= 107; q² < 2^110 fits a `u128`, and q²·q is two 64 × 64-bit partial
/// products, as in [`U256::mul_u128_u64`]. The 192-bit difference is then
/// one borrow away, and it fits an `i128` exactly when its high part is the
/// sign extension of the low part's top bit.
#[inline]
const fn residual(q: u64, sig: u64, raise: u32) -> Option<i128> {
    let n_lo = (sig as u128) << raise; // the bits from 128 up are dropped
    let n_hi = sig >> (128 - raise);
    let q2 = (q as u128) * (q as u128);
    #[allow(clippy::cast_possible_truncation)] // limb extraction
    let (c_lo, c_hi) = {
        let p0 = (q2 as u64 as u128) * (q as u128);
        let p1 = (q2 >> 64) * (q as u128) + (p0 >> 64);
        ((p1 << 64) | (p0 as u64 as u128), (p1 >> 64) as u64)
    };
    let lo = n_lo.wrapping_sub(c_lo);
    let hi = n_hi.wrapping_sub(c_hi).wrapping_sub((n_lo < c_lo) as u64);
    // lo < 2^127 needs hi = 0; lo >= 2^127 needs hi = 2^64 − 1 (−1).
    #[allow(clippy::cast_possible_wrap)] // the two's-complement reading is the point
    let d = lo as i128;
    if (d >= 0 && hi == 0) || (d < 0 && hi == u64::MAX) {
        Some(d)
    } else {
        None
    }
}

/// (q + 1)³ − q³ = 3q(q + 1) + 1, below 2^112 for q < 2^55.
#[inline]
const fn gap(q: u64) -> i128 {
    #[allow(clippy::cast_possible_wrap)] // below 2^112
    let g = (3 * (q as u128) * (q as u128 + 1) + 1) as i128;
    g
}

/// The correction and the final test from any start in [2^53, 2^54 − 1].
/// The module docs give the argument: the final test, or the binary
/// search, makes q exact whatever the start is.
///
/// The test works on the exact residual D = N − q³: q³ ≤ N < (q + 1)³ is
/// 0 ≤ D < 3q(q + 1) + 1, and a step moves q and D together (q − 1 adds
/// the new gap to D, q + 1 subtracts the old one), so one exact cube
/// serves every step. If the start is so far off that D does not fit an
/// `i128`, the binary search runs. Each step is the same test applied
/// unconditionally, so the steps compile without branches, as `sqrt`'s do.
#[inline]
const fn correct_from(start: u64, sig: u64, raise: u32, target: &U256) -> (u64, bool, u32, bool) {
    let mut q = start;
    if let Some(mut d) = residual(q, sig, raise) {
        let mut i = 0;
        while i < DOWN_STEPS {
            // Moves only while q > ⌊∛N⌋ >= 2^53, so q never drops below 2^53;
            // |d| stays below 2^127 + 2^112, then below 2^112 once nonnegative.
            let down = d < 0;
            q -= down as u64;
            if down {
                d += gap(q);
            }
            i += 1;
        }
        let mut i = 0;
        while i < UP_STEPS {
            let g = gap(q);
            let up = d >= g;
            if up {
                d -= g;
            }
            q += up as u64;
            i += 1;
        }
        if d >= 0 && d < gap(q) {
            #[allow(clippy::cast_possible_truncation)] // at most a few steps
            let steps = q.abs_diff(start) as u32;
            return (q, d != 0, steps, false);
        }
    }
    let q = floor_cbrt_search(target);
    (q, !cube(q).eq(target), DOWN_STEPS + UP_STEPS, true)
}

/// The fallback: ⌊∛N⌋ by a bitwise binary search from bit 52 down to bit 0,
/// with bit 53 preset because (2^53)³ = 2^159 <= N, keeping q³ <= N
/// throughout.
#[cold]
#[inline(never)]
const fn floor_cbrt_search(target: &U256) -> u64 {
    let mut root: u64 = 1 << 53;
    let mut bit: u32 = 53;
    while bit > 0 {
        bit -= 1;
        let cand = root | 1 << bit;
        if cube(cand).le(target) {
            root = cand;
        }
    }
    root
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The binary search alone, the reference for the self-checks.
    fn reference(sig: u64, raise: u32) -> u64 {
        floor_cbrt_search(&U256::from_u64_shl(sig, raise))
    }

    fn splitmix(state: &mut u64) -> u64 {
        *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// The measured window (module docs): over 65,536 seeded significands
    /// in every exponent residue, the binade edges, and significands of the
    /// subnormal form, the estimate lands within two units above and one
    /// below, the correction confirms it, and no input reaches the search.
    #[test]
    fn cbrt_estimate_stays_within_its_window() {
        let mut state = 0xC0BE_0001_u64;
        let (mut above, mut below) = (0_u64, 0_u64);
        let mut check = |sig: u64| {
            for raise in [107_u32, 108, 109] {
                let target = U256::from_u64_shl(sig, raise);
                let (q, sticky, steps, fell_back) = floor_cbrt(sig, raise, &target);
                let want = reference(sig, raise);
                assert_eq!(q, want, "sig {sig:#x} raise {raise}");
                assert_eq!(sticky, !cube(want).eq(&target));
                assert!(!fell_back, "fallback at sig {sig:#x} raise {raise}");
                let start = estimate(sig, raise);
                assert!(start <= want + 2 && start + 1 >= want, "window at {sig:#x}");
                assert!(steps <= 2);
                if start > want {
                    above += 1;
                }
                if start < want {
                    below += 1;
                }
            }
        };
        for _ in 0..65_536 / 3 {
            check(1 << 52 | splitmix(&mut state) >> 12);
        }
        for sig in [1 << 52, (1 << 52) + 1, (1 << 53) - 1, (1 << 53) - 2] {
            check(sig);
        }
        // Subnormal inputs arrive normalized; their significands are
        // shifted fractions, so their low bits are zero.
        for shift in 1..52 {
            check((1 << 52) | (splitmix(&mut state) >> 12 << shift & ((1 << 52) - 1)));
        }
        assert!(above > 0 && below > 0, "the window is used on both sides");
    }

    /// Starts far from the root, and at the ends of the clamp, reach the
    /// binary search and still return the exact root and flag.
    #[test]
    fn cbrt_fallback_is_exact_from_a_far_start() {
        let mut state = 0xC0BE_0002_u64;
        for _ in 0..2_000 {
            let sig = 1 << 52 | splitmix(&mut state) >> 12;
            for raise in [107_u32, 108, 109] {
                let target = U256::from_u64_shl(sig, raise);
                let want = reference(sig, raise);
                for start in [
                    1 << 53,
                    (1 << 54) - 1,
                    want.saturating_sub(5).max(1 << 53),
                    want + 4,
                ] {
                    let (q, sticky, _, fell_back) = correct_from(start, sig, raise, &target);
                    assert_eq!(q, want);
                    assert_eq!(sticky, !cube(want).eq(&target));
                    if start.abs_diff(want) > 3 {
                        assert!(fell_back);
                    }
                }
            }
        }
    }

    /// Perfect cubes and their neighbors: the flag is clear exactly on the
    /// cube, and the root moves by one across it.
    #[test]
    fn cbrt_perfect_cubes_and_neighbors() {
        // N = M·2^s is a cube of q when q = c·2^36 and c³ = M·2^(s − 108);
        // with s = 108, M = c³ for c in [2^(52/3), 2^(53/3)), c odd or even.
        let mut c: u64 = 165_141; // the smallest c with c³ >= 2^52
        while c * c * c < 1 << 53 {
            let sig = c * c * c;
            if sig >= 1 << 52 {
                let target = U256::from_u64_shl(sig, 108);
                let (q, sticky, _, fell_back) = floor_cbrt(sig, 108, &target);
                assert_eq!(q, c << 36);
                assert!(!sticky && !fell_back);
                for n in [sig - 1, sig + 1] {
                    if (1 << 52..1 << 53).contains(&n) {
                        let t = U256::from_u64_shl(n, 108);
                        let (q2, sticky2, _, _) = floor_cbrt(n, 108, &t);
                        assert_eq!(q2, reference(n, 108));
                        assert!(sticky2);
                    }
                }
            }
            c += 977;
        }
    }
}
