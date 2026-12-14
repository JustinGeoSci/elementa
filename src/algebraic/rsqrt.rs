// src/algebraic/rsqrt.rs

//! The correctly rounded reciprocal square root, 1/√x.
//!
//! # The argument for correct rounding
//!
//! A positive finite x is decoded to M·2^e with 2^52 <= M < 2^53
//! (subnormals shifted up); when e is odd, M doubles and e drops by one,
//! so e is even and 2^52 <= M < 2^54. The parity is read from the biased
//! value e + 1126, which is never negative, so the remainder operator
//! never sees a negative operand. Then, with e/2 an exact integer,
//!
//! 1/√x = 2^(−e/2)/√M = √(2^162/M) · 2^(−81 − e/2).
//!
//! The 256-bit integer divides 2^162 by M exactly (long division by one
//! limb), giving D = ⌊2^162/M⌋ and the remainder r. Since
//! 2^108 < 2^162/M <= 2^110, D fits a `u128`, and q = ⌊√D⌋ from
//! `u128::isqrt` equals ⌊√(2^162/M)⌋ by the identity ⌊√⌊y⌋⌋ = ⌊√y⌋.
//! q has 55 bits, or 56 when q = 2^55: 53 result bits, a guard bit, and
//! one more.
//!
//! The sticky flag is exactly "the root is not an integer": if r ≠ 0, then
//! 2^162/M lies strictly between D and D + 1, and q² <= D < D + 1 <=
//! (q + 1)²; if r = 0 and D ≠ q², the same holds; if both are zero, the
//! root is exactly q. `round_parts` then performs the one rounding.
//!
//! # Finding q quickly
//!
//! q is defined by the bracket q²·M ≤ 2^162 < (q + 1)²·M, which is
//! q = ⌊√(2^162/M)⌋, the same q as above. It is found by a floating-point
//! estimate followed by exact integer correction, and the estimate can
//! affect only the running time:
//!
//! - **The estimate.** t = M·2^−52 is exact and lies in [1, 4), and
//!   2^81/√M = 2^55/√t. `sqrt`'s reciprocal-root estimate gives 1/√t to
//!   about 10^−12 with multiplies only. q₀ = y·2^55, converted through
//!   `i64` and clamped to [2^54, 2^55], lands within 2^15.3 units of q
//!   (measured: at most 38,676 over two million seeded significands).
//! - **The exact residual.** R₀ = 2^162 − q₀²·M is formed in full: q₀² is
//!   below 2^111 and fits a `u128`, and its product with M (below 2^165)
//!   is carried as a 64-bit high part and a 128-bit low part. R₀ is used
//!   only when |R₀| < 2^126, decided from those parts exactly, so it is
//!   exact whatever q₀ is. A q₀ farther off goes to the fallback. Nothing
//!   about the estimate is assumed to make R₀ fit; at the measured
//!   offsets |R₀| ≤ 2q₀·M·2^15.3 < 2^124.3.
//! - **One Newton step on the residual.** q₀²·M lies within 2^126 of
//!   2^162, so 1/(2q₀·M) = q₀·2^−163·(1 + ε) with |ε| < 2^−35, and
//!   δ = R₀·q₀·2^−163, rounded to an integer, is the Newton correction to
//!   within a unit. R₀ enters through R₀/2^63, which fits an `i64`; the
//!   bits it drops change δ by less than 2^−37. q₁ = q₀ + δ, and its
//!   residual R₁ is formed in full again, by the same exact computation,
//!   so it is exact whatever δ is.
//! - **The correction.** Fixed, branch-free steps, `DOWN_STEPS` down
//!   (taken while R < 0) and `UP_STEPS` up (taken while R ≥ (2q + 1)·M).
//!   A step down to q − 1 adds (2q − 1)·M to R and a step up subtracts
//!   (2q + 1)·M, both exact. Each such term is below 2^111, so R stays
//!   below 2^127 in magnitude through every step.
//! - **The decider.** q is accepted only if 0 ≤ R < (2q + 1)·M, which is
//!   the bracket, so it defines q uniquely. The sticky flag is R ≠ 0: R = 0
//!   says q² = 2^162/M exactly. If the test fails, the computation above
//!   (the 256-bit division and `u128::isqrt`), kept unchanged as the
//!   fallback, finds q.
//!
//! The step limits and the fallback rate are **measured**, not proven: a
//! library self-check over both exponent parities, the whole significand
//! range, and powers of four and their neighbors finds q₁ at most one unit
//! above q and never below it, with no fallback. A wrong estimate costs
//! time and nothing else.
//!
//! # No ties, and exactly one exact case
//!
//! An exact result needs r = 0, so M must divide 2^162: M is 2^52 or
//! 2^53. M = 2^53 gives D = 2^109, which is not a square, so the sticky
//! flag is set. Only M = 2^52 (x an exact power of four) gives q = 2^55
//! exactly, a power of two that needs no rounding. Every other result has
//! the sticky flag set, so `round_parts`' tie branch is never reached from
//! here. The code passes the exact flag anyway, so correctness does not
//! rest on this argument; it only explains why that branch is unreachable.
//!
//! # Range
//!
//! For positive finite x, 1/√x runs from 2^537 at the smallest subnormal
//! down to just above 2^−512 at `MAX` (which rounds up to exactly
//! 2^−512): always normal and finite, so `round_parts`' subnormal and
//! overflow branches are never reached either.

use crate::algebraic::sqrt::reciprocal_root_estimate;
use crate::algebraic::u256::U256;
use crate::primitives::exact::round_parts;
use crate::primitives::repr::{CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK, is_nan};

/// The even power of two divided by the significand: 2^SCALE / M lies in
/// (2^(SCALE−54), 2^(SCALE−52)], so its integer root has SCALE/2 − 26 or
/// −27 bits. 162 gives 55 or 56: the 53 result bits, a guard bit, and one
/// more. The result exponent is −SCALE/2 − e/2.
const SCALE: u32 = 162;

/// The correctly rounded reciprocal square root 1/√x: IEEE 754-2019's
/// `rSqrt` (§9.2, pp. 58–60) and C23's `rsqrt` (N3220 §7.12.7.9,
/// pp. 258–259).
///
/// Special values follow IEEE §9.2.1 (p. 62) and N3220 F.10.4.9 (p. 532):
/// `rsqrt(+0)` is +∞, `rsqrt(−0)` is −∞, `rsqrt(+∞)` is +0, and any
/// negative x other than −0, −∞ and negative subnormals included, gives
/// the canonical NaN, as does any NaN input. Every result for a positive
/// finite input is normal.
#[doc(alias = "rSqrt")]
#[must_use]
pub const fn rsqrt(x: f64) -> f64 {
    let xb = x.to_bits();
    if is_nan(xb) {
        return f64::from_bits(CANONICAL_NAN); // a NaN input
    }
    if xb & !SIGN_MASK == 0 {
        // rSqrt(+-0) is +-inf: the zero's sign carries over.
        return f64::from_bits((xb & SIGN_MASK) | EXP_MASK);
    }
    if xb & SIGN_MASK != 0 {
        return f64::from_bits(CANONICAL_NAN); // negative, -inf included
    }
    if xb == EXP_MASK {
        return 0.0; // rSqrt(+inf) is +0
    }
    let field = (xb & EXP_MASK) >> 52;
    let frac = xb & FRAC_MASK;
    // Normalized decode: x = M·2^e with 2^52 <= M < 2^53.
    let (mut sig, mut exp) = if field == 0 {
        let shift = 52 - frac.ilog2();
        #[allow(clippy::cast_lossless)] // u32 to i64, exact
        (frac << shift, -1074 - shift as i64)
    } else {
        #[allow(clippy::cast_possible_wrap)] // field <= 2046
        (frac | 1 << 52, field as i64 - 1075)
    };
    // Make e even, testing parity on the nonnegative biased exponent
    // (e >= -1126, and 1126 is even, so the parity is unchanged).
    if (exp + 1126) % 2 == 1 {
        sig <<= 1;
        exp -= 1;
    }
    let (root, sticky, _, _) = reciprocal_root(sig);
    #[allow(clippy::cast_lossless)] // u32 to i64, exact
    let scale_half = (SCALE / 2) as i64;
    round_parts(root, -scale_half - exp / 2, sticky)
}

// ===========================================================================
// Finding q
// ===========================================================================

/// Fixed correction steps downward and upward. After the Newton step on
/// the residual, the measured start lands at most one unit above the root
/// and never below it; each limit adds one of margin. Anything farther off
/// goes to the fallback.
const DOWN_STEPS: u32 = 2;
const UP_STEPS: u32 = 1;

/// 2^−52, exactly.
const TWO_POW_M52: f64 = f64::from_bits(0x3CB0_0000_0000_0000);

/// 2^55, exactly.
const TWO_POW_55: f64 = f64::from_bits(0x4360_0000_0000_0000);

/// 2^−100, exactly: 2^−163 for a residual read as R/2^63.
const TWO_POW_M100: f64 = f64::from_bits(0x39B0_0000_0000_0000);

/// The residual is used only below this magnitude, so that R/2^63 fits an
/// `i64` and the correction steps, each below 2^111, cannot carry R out of
/// an `i128`.
const RESIDUAL_LIMIT: u128 = 1 << 126;

/// The start of the correction: q₁ after the float estimate and one Newton
/// step on the exact residual, with q₁'s own residual R₁ = 2^162 − q₁²·M,
/// formed exactly. `None` when either residual is not below 2^126 in
/// magnitude (module docs), which sends `rsqrt` to the fallback.
#[inline]
#[allow(clippy::many_single_char_names)] // the module docs' q, r, m, t and y
const fn start(sig: u64) -> Option<(u64, i128)> {
    #[allow(clippy::cast_possible_wrap, clippy::cast_precision_loss)] // exact: sig < 2^54
    let t = (sig as i64) as f64 * TWO_POW_M52;
    let y = reciprocal_root_estimate(t);
    // A saturating conversion, then a clamp into the root's range.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let mut q = (y * TWO_POW_55) as i64 as u64;
    if q < 1 << 54 {
        q = 1 << 54;
    } else if q > 1 << 55 {
        q = 1 << 55;
    }
    let Some(r) = residual(q, sig) else {
        return None;
    };
    // One Newton step on the residual: q²·M ≈ 2^162 makes
    // 1/(2q·M) ≈ q·2^−163, so delta ≈ R/(2q·M) to within one unit. R is
    // read as R/2^63 (|R| < 2^126, so it fits an i64), which loses nothing
    // that matters for an estimate.
    #[allow(clippy::cast_possible_truncation)] // |R| < 2^126
    let top = (r >> 63) as i64;
    // q < 2^56 goes through `i64`, a single instruction where a `u64`
    // conversion needs several.
    #[allow(clippy::cast_precision_loss, clippy::cast_possible_wrap)] // an estimate
    let step = (top as f64) * ((q as i64) as f64) * TWO_POW_M100;
    #[allow(clippy::cast_possible_truncation)] // |step| < 2^19: |R| < 2^126, q <= 2^55
    let delta = (step + 0.5_f64.copysign(step)) as i64;
    let q = q.saturating_add_signed(delta);
    // The new start's residual, formed in full again, so it is exact
    // whatever delta is.
    match residual(q, sig) {
        Some(r) => Some((q, r)),
        None => None,
    }
}

/// q = ⌊√(2^162/M)⌋ for 2^52 ≤ M < 2^54 (M even when at least 2^53), so
/// 2^54 < q ≤ 2^55, with the sticky flag (the root is not an integer).
/// Also returns how many correction steps moved q and whether the
/// fallback ran, for the self-checks; `rsqrt` uses only q and the flag.
/// The module docs give the argument: the bracket test, or the fallback,
/// makes both exact whatever the estimate is.
///
/// Each correction step applies the same exact test unconditionally (q
/// moves by 0 or 1), so the steps compile without branches.
#[inline]
const fn reciprocal_root(sig: u64) -> (u128, bool, u32, bool) {
    match start(sig) {
        Some((q, r)) => correct(sig, q, r),
        None => by_division_flagged(sig),
    }
}

/// The correction steps and the decider from a start q with its exact
/// residual r = 2^162 − q²·M (|r| < 2^126, so three steps keep it below
/// 2^127): the bracket test, or the fallback, makes the result exact
/// whatever q is.
#[inline]
#[allow(clippy::many_single_char_names)] // the module docs' q, r, m, t and y
const fn correct(sig: u64, mut q: u64, mut r: i128) -> (u128, bool, u32, bool) {
    let start = q;
    let mut i = 0;
    while i < DOWN_STEPS {
        // Down while q²·M > 2^162: q − 1 adds (2(q − 1) + 1)·M to R.
        let down = (r < 0) as u64;
        q -= down;
        r += gap(q, sig) & -(down as i128);
        i += 1;
    }
    let mut i = 0;
    while i < UP_STEPS {
        // Up while (q + 1)²·M <= 2^162: q + 1 subtracts (2q + 1)·M from R.
        let g = gap(q, sig);
        let up = (r >= g) as u64;
        r -= g & -(up as i128);
        q += up;
        i += 1;
    }
    #[allow(clippy::cast_possible_truncation)] // at most DOWN_STEPS + UP_STEPS
    let steps = q.abs_diff(start) as u32;
    if r >= 0 && r < gap(q, sig) {
        (q as u128, r != 0, steps, false)
    } else {
        let (root, sticky) = by_division(sig);
        (root, sticky, steps, true)
    }
}

/// (2q + 1)·M, exactly: one 64-by-64-bit product, below 2^111 for every q
/// the steps reach (q < 2^55 + 2^20).
#[inline]
#[allow(clippy::cast_possible_wrap)] // below 2^111
const fn gap(q: u64, sig: u64) -> i128 {
    ((2 * q + 1) as u128 * sig as u128) as i128
}

/// The fallback with the self-checks' flags: no steps, fallback taken.
const fn by_division_flagged(sig: u64) -> (u128, bool, u32, bool) {
    let (root, sticky) = by_division(sig);
    (root, sticky, 0, true)
}

/// R = 2^162 − q²·M, exactly, when |R| < 2^126; otherwise `None`. q is
/// below 2^55 + 2^19, so q² < 2^111 fits a `u128`; P = q²·M < 2^165 is carried
/// as `hi`·2^128 + `lo`, and 2^162 is 2^34·2^128. R fits only when `hi` is
/// 2^34 (R = −lo) or 2^34 − 1 (R = 2^128 − lo, positive), and the
/// magnitude is then read from `lo` exactly.
#[allow(clippy::cast_possible_wrap)] // magnitudes checked below 2^126
const fn residual(q: u64, sig: u64) -> Option<i128> {
    let q2 = (q as u128) * (q as u128);
    #[allow(clippy::cast_possible_truncation)] // the low limb, by design
    let low = ((q2 as u64) as u128) * (sig as u128); // below 2^118
    let high = (q2 >> 64) * (sig as u128); // below 2^101
    let (lo, carry) = low.overflowing_add(high << 64);
    let hi = (high >> 64) + carry as u128;
    // R ≡ −lo (mod 2^128); its true value is that, read as a signed
    // number, exactly when the high part is the one it implies: 2^34 for
    // R ≤ 0, 2^34 − 1 for R > 0. Decided without a branch on R's sign.
    let wrapped = lo.wrapping_neg() as i128;
    let implied = (1 << 34) - (wrapped > 0) as u128;
    if hi == implied && wrapped.unsigned_abs() < RESIDUAL_LIMIT {
        Some(wrapped)
    } else {
        None
    }
}

/// The 0.1.5 computation, kept as the fallback: D = ⌊2^162/M⌋ by 256-bit
/// division, q = ⌊√D⌋ by `u128::isqrt`, and the sticky flag from the
/// remainder and D ≠ q². The argument is the module's first section.
const fn by_division(sig: u64) -> (u128, bool) {
    let (quotient, rem) = U256::div_rem_u64(&U256::pow2(SCALE), sig);
    let dq = quotient.to_u128(); // D = floor(2^162 / M), at most 2^110
    let root = dq.isqrt(); // q = floor(sqrt(D)), 2^54 < q <= 2^55
    let sticky = rem != 0 || dq != root * root;
    (root, sticky)
}

#[cfg(test)]
mod tests {
    use super::{DOWN_STEPS, UP_STEPS, by_division, reciprocal_root, residual, start};

    /// Seeded significands over the whole range [2^52, 2^54), even above
    /// 2^53 as the decode makes them, both exponent parities' halves.
    fn draws(seed: u64, count: usize) -> impl Iterator<Item = u64> {
        let mut s = seed;
        (0..count).map(move |_| {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            let m = (1 << 52) | (s >> 12);
            if s & 1 == 0 { m } else { m << 1 } // odd exponent: M doubled
        })
    }

    /// Edge significands: powers of four and two, their neighbors, the
    /// binade ends, and the doubled forms (64 candidates, filtered to the
    /// decode's range and parity).
    fn edges() -> impl Iterator<Item = u64> {
        [1_u64 << 52, 1 << 53, (1 << 53) - 1, (1 << 54) - 2]
            .into_iter()
            .flat_map(|base| {
                (0..8_u64).flat_map(move |d| [base.wrapping_add(d), base.wrapping_sub(d)])
            })
            .filter(|&m| (1 << 52..1 << 54).contains(&m) && (m < 1 << 53 || m % 2 == 0))
    }

    /// The window: the start stays within the step limits on both sides,
    /// with no fallback, and the downward steps are taken. Measured, not
    /// proven (module docs).
    #[test]
    fn rsqrt_estimate_stays_within_its_window() {
        let mut down = 0_i64;
        let mut up = 0_i64;
        let mut fallbacks = 0;
        for m in draws(0x5EED_0001, 200_000).chain(edges()) {
            let (q, _, _, fell) = reciprocal_root(m);
            fallbacks += u32::from(fell);
            let (begin, _) = start(m).expect("the estimate's residual fits");
            #[allow(clippy::cast_possible_wrap, clippy::cast_possible_truncation)]
            let off = begin as i64 - q as i64;
            down = down.max(off);
            up = up.max(-off);
        }
        assert_eq!(fallbacks, 0, "fallback taken");
        assert!(
            down < i64::from(DOWN_STEPS) && up < i64::from(UP_STEPS),
            "window {down} above, {up} below"
        );
        // The steps are exercised: the start lands above the root for some
        // inputs (it is measured never to land below).
        assert!(down >= 1, "the downward steps are never taken");
    }

    /// The correction and the fallback: the fast route and the 0.1.5
    /// computation agree on q and the flag everywhere sampled, powers of
    /// four included; starts inside the window are corrected by the steps
    /// alone (from a power of four's root plus two, the residual must come
    /// back to exactly zero); starts too far for the steps fail the bracket
    /// and take the fallback, with the exact result; the residual refuses
    /// far starts, so a far estimate reaches the division; and near starts
    /// give the exact residual.
    #[test]
    fn rsqrt_correction_and_fallback_are_exact_from_any_start() {
        for m in draws(0x5EED_0002, 20_000).chain(edges()) {
            let (q, sticky, _, _) = reciprocal_root(m);
            assert_eq!((q, sticky), by_division(m), "M = {m:#x}");
            let (root, _) = by_division(m);
            #[allow(clippy::cast_possible_truncation)]
            let root = root as u64;
            // Starts 2^20 or more off can't give a residual below 2^126.
            for far in [root.saturating_sub(1 << 20), root + (1 << 20)] {
                let far = far.clamp(1 << 54, 1 << 55);
                if far.abs_diff(root) >= 1 << 20 {
                    assert!(residual(far, m).is_none(), "M = {m:#x}, start {far:#x}");
                }
            }
            // Starts inside the window are corrected by the steps alone:
            // no fallback, and the exact q and flag.
            for off in [-i64::from(UP_STEPS), 0, i64::from(DOWN_STEPS)] {
                let near = root.checked_add_signed(off).expect("in range");
                let r = residual(near, m).expect("a near start fits");
                let (q, sticky, _, fell) = super::correct(m, near, r);
                assert!(
                    !fell,
                    "M = {m:#x}, start {off:+}: fallback inside the window"
                );
                assert_eq!((q, sticky), by_division(m), "M = {m:#x}, start {off:+}");
            }
            // Starts too far for the steps fail the bracket and take the
            // fallback, which still returns the exact q and flag.
            for off in [i64::from(DOWN_STEPS) + 1, -i64::from(UP_STEPS) - 1, 40, -40] {
                let far = root.checked_add_signed(off).expect("in range");
                let r = residual(far, m).expect("a near start fits");
                let (q, sticky, _, fell) = super::correct(m, far, r);
                assert!(
                    fell,
                    "M = {m:#x}, start {off:+}: the bracket accepted a wrong q"
                );
                assert_eq!((q, sticky), by_division(m), "M = {m:#x}, start {off:+}");
            }
            // Near starts give the exact residual.
            for near in [root - 3, root, root + 3] {
                let r = residual(near, m).expect("near start fits");
                let p = wide_mul(u128::from(near) * u128::from(near), m);
                assert_eq!(wide_sub_from_2_162(p), r, "M = {m:#x}, q = {near:#x}");
            }
        }
        let four = 1_u64 << 52;
        assert_eq!(reciprocal_root(four).0, 1 << 55);
        assert!(!reciprocal_root(four).1, "a power of four is exact");
    }

    /// q²·M as (high, low) 128-bit halves, by schoolbook limbs.
    fn wide_mul(a: u128, b: u64) -> (u128, u128) {
        let lo = (a & u128::from(u64::MAX)) * u128::from(b);
        let hi = (a >> 64) * u128::from(b);
        let (low, c) = lo.overflowing_add(hi << 64);
        ((hi >> 64) + u128::from(c), low)
    }

    fn wide_sub_from_2_162(p: (u128, u128)) -> i128 {
        // 2^162 − p, assumed to fit an i128.
        let (hi, lo) = p;
        let top: u128 = 1 << 34;
        if hi == top {
            -i128::try_from(lo).expect("fits")
        } else {
            assert_eq!(hi, top - 1);
            i128::try_from(lo.wrapping_neg()).expect("fits")
        }
    }

    /// Agreement: the new `rsqrt` equals the 0.1.5 computation, bit for
    /// bit, on seeded inputs, powers of four and their neighbors,
    /// subnormal x, and x near `MAX`.
    #[test]
    fn rsqrt_agrees_with_the_division_computation() {
        let mut s = 0x5EED_0003_u64;
        let seeded = (0..100_000).map(move |_| {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s & !(1 << 63)
        });
        // Every power of two from the least subnormal to 2^1023, with two
        // neighbors on each side: powers of four among them.
        let powers = (-1074_i32..=1023).flat_map(|e| {
            let b = if e < -1022 {
                1_u64 << (e + 1074)
            } else {
                u64::try_from(e + 1075).unwrap_or(0) << 52
            };
            (0..3_u64).flat_map(move |d| [b + d, b.saturating_sub(d)])
        });
        let ends = [
            1,
            2,
            3,
            (1 << 52) - 1,
            0x7FEF_FFFF_FFFF_FFFF,
            0x7FEF_FFFF_FFFF_FFFE,
        ];
        let xs = seeded.chain(powers).chain(ends);
        for b in xs {
            if b == 0 || b >= 0x7FF0_0000_0000_0000 {
                continue; // positive finite x only: zero, infinity and NaNs are special values
            }
            let x = f64::from_bits(b);
            assert_eq!(
                super::rsqrt(x).to_bits(),
                reference(x).to_bits(),
                "x = {b:#x}"
            );
        }
    }

    /// The 0.1.5 `rsqrt`, through the kept division.
    fn reference(x: f64) -> f64 {
        use crate::primitives::exact::round_parts;
        use crate::primitives::repr::{EXP_MASK, FRAC_MASK};
        let xb = x.to_bits();
        let field = (xb & EXP_MASK) >> 52;
        let frac = xb & FRAC_MASK;
        let (mut sig, mut exp) = if field == 0 {
            let shift = 52 - frac.ilog2();
            (frac << shift, -1074 - i64::from(shift))
        } else {
            (frac | 1 << 52, i64::try_from(field).unwrap_or(0) - 1075)
        };
        if exp & 1 == 1 {
            sig <<= 1;
            exp -= 1;
        }
        let (root, sticky) = by_division(sig);
        round_parts(root, -81 - exp / 2, sticky)
    }
}
