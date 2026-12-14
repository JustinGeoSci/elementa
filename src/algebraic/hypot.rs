// src/algebraic/hypot.rs

//! The Euclidean norms `hypot`, `hypot3`, and `hypotn`: √(Σxᵢ²), correctly
//! rounded, all computed by one engine with one proof.
//!
//! # The argument for correct rounding
//!
//! The special values are decided from bits alone, following IEEE 754-2019
//! §9.2.1 (p. 62) and its extension to more terms: an infinite operand
//! gives +∞ even when another is NaN, so `hypot(±∞, NaN)` is +∞; any
//! remaining NaN gives the canonical NaN. The engine below states how.
//!
//! For finite operands, each square is formed exactly in integers (a raw
//! significand is below 2^53, so its square is below 2^106) and placed in
//! the exact accumulator at twice its raw exponent: the smallest placement,
//! a subnormal squared, lands at the accumulator's least significant bit
//! (2^-1074 squared is 2^-2148), so every shift is nonnegative and the
//! accumulator holds x² + y² **exactly**. The magnitude stays below 2^2049
//! (two squares each below 2^2048), far inside the accumulator's bound.
//! The square-root extraction then returns the correctly rounded root with
//! exactly one rounding, exact ties decided exactly.
//!
//! # Where the ties live
//!
//! A Pythagorean triple (X, Y, Z) with Z odd in [2^53, 2^54) makes
//! `hypot(X, Y)` an exact midpoint: doubles there are spaced 2 apart. For
//! a primitive triple, Z = m² + n² with m, n of opposite parity, so
//! Z ≡ 1 (mod 4) and the tie rounds **down** to the even neighbor Z − 1.
//! A triple scaled by c ≡ 3 (mod 4) with cZ odd and still in [2^53, 2^54)
//! has cZ ≡ 3 (mod 4), so the tie rounds **up**. Both directions are
//! pinned by tests. **No subnormal result can tie:** x² + y² is a whole
//! multiple of 2^-2148, while a subnormal midpoint (2a + 1)·2^-1075
//! squared is (2a + 1)²/4 of that unit, not an integer, so no test
//! should go looking for one.
//!
//! Zeros need no special path: `hypot(±0, ±0)` accumulates nothing and
//! the extraction returns +0, and `hypot(x, ±0)` is √(x²) = |x| exactly.
//!
//! # `hypot`'s fast path
//!
//! Two arguments are by far the common case, so `hypot` first tries a
//! faster route that returns the same bits: an estimate from the crate's
//! own correctly rounded `sqrt`, then an exact decision of which double is
//! the correctly rounded root, by comparing the exact x² + y² against the
//! squares of the midpoints next to the estimate. The engine above stays
//! as the accurate path, for tiny inputs and for anything the fast path can't
//! confirm. Its argument is written at [`hypot_fast`]. Since the correctly
//! rounded result is unique, both routes return identical bits wherever
//! both apply, and `hypot` agrees bit for bit with `hypotn(&[x, y])`.

use crate::algebraic::root::sqrt_of_acc;
use crate::arith::eft::{two_product, two_sum};
use crate::primitives::exact::Exact;
use crate::primitives::repr::{CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK, is_nan};

/// Adds the square of the finite value with these bits, exactly, to the
/// accumulator. A zero contributes nothing.
const fn add_square(acc: &mut Exact, bits: u64) {
    let field = (bits & EXP_MASK) >> 52;
    let frac = bits & FRAC_MASK;
    let (sig, raw_exponent) = if field == 0 {
        (frac, -1074_i64)
    } else {
        #[allow(clippy::cast_possible_wrap)] // field <= 2046
        (frac | 1 << 52, field as i64 - 1075)
    };
    if sig == 0 {
        return; // a zero contributes nothing
    }
    // sig^2 < 2^106 fits u128; the smallest exponent, 2*(-1074), lands the
    // square exactly on the accumulator's least significant bit.
    #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)] // 0..=4090
    acc.add(
        false,
        (sig as u128) * (sig as u128),
        (2 * raw_exponent + 2148) as u32,
    );
}

// ===========================================================================
// The engine: one code path and one proof for hypot, hypot3, and hypotn
// ===========================================================================

/// The correctly rounded √(Σxᵢ²) of a slice, with the special-value rules
/// of all three public functions.
///
/// - **Every square is exact** and placed exactly (see `add_square`).
/// - **The accumulator cannot overflow for any slice.** A slice occupies at
///   most `isize::MAX` bytes, so it holds fewer than 2^60 `f64`s; each
///   square is below 2^2048, so the sum is below 2^2108: 4,256 bits at the
///   accumulator's unit 2^−2148, inside its 4,260-bit magnitude bound.
/// - **Order does not matter:** the sum is exact, so it is the same in any
///   order, and the result is symmetric in the arguments and their signs.
/// - **One rounding,** with exact ties to even, by `sqrt_of_acc`. Ties
///   exist: a Pythagorean quadruple a² + b² + c² = d² with d odd in
///   [2^53, 2^54) puts `hypot3` exactly on a midpoint, and unlike a
///   primitive Pythagorean triple's hypotenuse, d can be 1 or 3 (mod 4),
///   so both directions occur without any scaling. No subnormal result can
///   tie, for any number of terms: the sum is a whole multiple of
///   2^−2148, while a subnormal midpoint (2a + 1)·2^−1075 squared is
///   (2a + 1)²/4 of that unit, not an integer.
/// - **No term is ever dropped:** a square far below the others still
///   reaches the sticky flag, so it still turns an exact tie into a
///   round-up.
/// - **Special values:** an infinity returns +∞ at once. It wins over
///   everything, a NaN included, so returning early is exact. A NaN only
///   sets a flag, so an infinity later in the slice still wins. All zeros
///   and the empty slice leave the sum at zero, which `sqrt_of_acc`
///   returns as +0. A single element gives √(M²·4^e) = M·2^e = |x|
///   exactly.
/// - **No panic:** the loop indexes only with `i < xs.len()`.
pub(super) const fn hypot_engine(xs: &[f64]) -> f64 {
    let mut acc = Exact::zero();
    let mut saw_nan = false;
    let mut i = 0;
    while i < xs.len() {
        let bits = xs[i].to_bits();
        if bits & !SIGN_MASK == EXP_MASK {
            return f64::INFINITY; // an infinity wins over everything, NaN included
        }
        if is_nan(bits) {
            saw_nan = true; // no early return: a later infinity must still win
        } else {
            add_square(&mut acc, bits);
        }
        i += 1;
    }
    if saw_nan {
        return f64::from_bits(CANONICAL_NAN);
    }
    sqrt_of_acc(&acc)
}

// ===========================================================================
// hypot's fast path: a sqrt estimate decided by exact midpoint comparison
// ===========================================================================

/// Below this magnitude (as bits: 2⁻⁹⁶⁰) the larger argument goes to the
/// exact engine, so the fast path never meets a subnormal square.
pub(super) const FAST_MIN_BITS: u64 = (1023 - 960) << 52;

/// The early return's gap: b < 2^(k − 60) returns a.
pub(super) const EARLY_GAP: i64 = 60;

/// The correction steps the fast path allows before handing the input to
/// the exact engine (claim 3 at [`hypot_fast`]).
const STEPS: u32 = 2;

/// The filter's factor: a sign is decided when the computed sum exceeds
/// `FILTER_C`·u times the computed sum of magnitudes (claim 4).
const FILTER_C: f64 = 8.0;

/// u = 2⁻⁵³, the unit roundoff.
pub(super) const U: f64 = 1.0 / 9_007_199_254_740_992.0;

/// 2^k as a double, for −1022 ≤ k ≤ 1023 (a normal power of two).
#[inline]
pub(super) const fn pow2(k: i64) -> f64 {
    #[allow(clippy::cast_sign_loss, reason = "k + 1023 is in 1..=2046")]
    f64::from_bits(((k + 1023) as u64) << 52)
}

/// 2^(−k) for −960 ≤ k ≤ 1023, as one double: a normal power of two up
/// to k = 1022, and the subnormal 2⁻¹⁰²³ (a single bit, exactly
/// representable) at k = 1023. Multiplying by it is exact whenever the
/// product is normal, which claim 2 at [`hypot_fast`] shows for both
/// scaled operands: the factor's own exponent range does not matter, only
/// the product's.
#[inline]
pub(super) const fn inv_pow2(k: i64) -> f64 {
    if k <= 1022 {
        pow2(-k)
    } else {
        f64::from_bits(1 << 51) // 2^−1023
    }
}

/// Adds the finite double t to the accumulator exactly.
pub(super) const fn add_term(acc: &mut Exact, t: f64) {
    let bits = t.to_bits();
    let field = (bits & EXP_MASK) >> 52;
    let frac = bits & FRAC_MASK;
    let (sig, exp) = if field == 0 {
        (frac, -1074_i64)
    } else {
        #[allow(clippy::cast_possible_wrap)] // field <= 2046
        (frac | 1 << 52, field as i64 - 1075)
    };
    if sig != 0 {
        // exp >= -1074, so the shift exp + 2148 is 1074..=3119.
        #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
        acc.add(bits & SIGN_MASK != 0, sig as u128, (exp + 2148) as u32);
    }
}

/// The sign (−1, 0 or 1) of the exact sum `base` + t5 + t6, where `base`
/// and `mag` are the left-to-right sum of the five shared terms and of
/// their magnitudes, carried on: the filter of claim 4, then, inside its
/// band, the exact accumulator over all seven terms.
#[inline]
const fn sign_of_sum(base: f64, mag: f64, t: &[f64; 7]) -> i32 {
    let sum = base + t[5] + t[6];
    let mag = mag + t[5].abs() + t[6].abs();
    let bound = FILTER_C * U * mag; // a power-of-two product: exact
    if sum > bound {
        return 1;
    }
    if sum < -bound {
        return -1;
    }
    exact_sign(t)
}

/// The exact sign of the sum of seven doubles, by the exact accumulator.
/// Reached only inside the filter's band, which holds every exact tie.
#[cold]
#[inline(never)]
const fn exact_sign(t: &[f64; 7]) -> i32 {
    let mut acc = Exact::zero();
    let mut i = 0;
    while i < 7 {
        add_term(&mut acc, t[i]);
        i += 1;
    }
    if acc.is_zero() {
        0
    } else if acc.is_negative() {
        -1
    } else {
        1
    }
}

/// Where the estimate r stands against the correctly rounded root.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Step {
    Up,
    Down,
    Here,
}

/// The exact squares and their rounded sum, scaled: S = x2h + x2l + y2h +
/// y2l exactly, s = fl(x2h + y2h) = `s_hi` with `s_err` its exact error.
struct Squares {
    s_hi: f64,
    s_err: f64,
    x2l: f64,
    y2l: f64,
}

/// The five terms of S − r² = d0 + `s_err` + x2l + y2l − r2l, all exact
/// doubles, with d0 = s − r2h exact by Sterbenz's lemma (r² is within a
/// few ulps of s, claim 3), and their left-to-right sum and magnitude.
#[inline]
const fn residual(r: f64, q: &Squares) -> ([f64; 5], f64, f64) {
    let (r2h, r2l) = two_product(r, r);
    let t = [q.s_hi - r2h, q.s_err, q.x2l, q.y2l, -r2l];
    let sum = t[0] + t[1] + t[2] + t[3] + t[4];
    let mag = t[0].abs() + t[1].abs() + t[2].abs() + t[3].abs() + t[4].abs();
    (t, sum, mag)
}

/// Decides which way, if any, r must move: the signs of S − m² for the
/// midpoint m above r and the one below, ties to the even neighbor.
///
/// Kept as a plain function rather than the `false` case of a const
/// generic: folding a disabled tie branch out of a generic body leaves
/// different MIR (mutable bindings, extra blocks), and the compiled copy
/// carried about a dozen extra moves and branches on paths this function
/// runs every call. The tie behavior lives in `position_tie_up`, and
/// `position_with` folds to one or the other at compile time, so every
/// call site and test keeps its name.
#[inline]
const fn position(r: f64, q: &Squares) -> Step {
    let (t, base, mag) = residual(r, q);
    let bits = r.to_bits();
    // ulp(r) = 2^(e − 52) for r in [2^e, 2^(e+1)); h is half of it.
    let ulp = f64::from_bits(bits & EXP_MASK) * (2.0 * U);
    let h = 0.5 * ulp;
    let odd = bits & 1 != 0;
    // S − (r + h)² = (S − r²) − 2rh − h², with 2rh = r·ulp and h² exact
    // power-of-two multiples.
    let up = sign_of_sum(
        base,
        mag,
        &[t[0], t[1], t[2], t[3], t[4], -(r * ulp), -(h * h)],
    );
    if up > 0 || (up == 0 && odd) {
        return Step::Up;
    }
    if up == 0 {
        return Step::Here; // a tie above r, and r is even
    }
    // The gap below a power of two is half the gap above it.
    let h_lo = if bits & FRAC_MASK == 0 { 0.5 * h } else { h };
    // S − (r − h_lo)² = (S − r²) + 2r·h_lo − h_lo².
    let dn = sign_of_sum(
        base,
        mag,
        &[
            t[0],
            t[1],
            t[2],
            t[3],
            t[4],
            r * (2.0 * h_lo),
            -(h_lo * h_lo),
        ],
    );
    if dn < 0 || (dn == 0 && odd) {
        return Step::Down;
    }
    Step::Here
}

/// `position` for the tie route: the caller knows one further strictly
/// positive term was dropped from S, so an exact tie on either midpoint
/// sits in truth just above it and is pushed upward.
#[inline]
const fn position_tie_up(r: f64, q: &Squares) -> Step {
    let (t, base, mag) = residual(r, q);
    let bits = r.to_bits();
    // ulp(r) = 2^(e − 52) for r in [2^e, 2^(e+1)); h is half of it.
    let ulp = f64::from_bits(bits & EXP_MASK) * (2.0 * U);
    let h = 0.5 * ulp;
    // S − (r + h)² = (S − r²) − 2rh − h², with 2rh = r·ulp and h² exact
    // power-of-two multiples. No parity test: a mapped tie never reaches
    // a ties-to-even decision.
    let mut up = sign_of_sum(
        base,
        mag,
        &[t[0], t[1], t[2], t[3], t[4], -(r * ulp), -(h * h)],
    );
    if up == 0 {
        up = 1; // the dropped term pushes an exact tie upward
    }
    if up > 0 {
        return Step::Up;
    }
    // The gap below a power of two is half the gap above it.
    let h_lo = if bits & FRAC_MASK == 0 { 0.5 * h } else { h };
    // S − (r − h_lo)² = (S − r²) + 2r·h_lo − h_lo².
    let mut dn = sign_of_sum(
        base,
        mag,
        &[
            t[0],
            t[1],
            t[2],
            t[3],
            t[4],
            r * (2.0 * h_lo),
            -(h_lo * h_lo),
        ],
    );
    if dn == 0 {
        dn = 1; // S sits just above the midpoint below r
    }
    if dn < 0 {
        return Step::Down;
    }
    Step::Here
}

/// The two midpoint deciders behind one name: `TIE_UP` folds to
/// [`position_tie_up`] or `position` at compile time.
#[inline]
const fn position_with<const TIE_UP: bool>(r: f64, q: &Squares) -> Step {
    if TIE_UP {
        position_tie_up(r, q)
    } else {
        position(r, q)
    }
}

/// Newton steps for 1/√t in route A's estimate.
pub(super) const RSQRT_STEPS: u32 = 4;

/// Route A's estimate of √S: a multiply-only reciprocal square root of
/// s = fl(x2h + y2h), then one residual step on the exact squares
/// (claim 3 at [`hypot_fast`]).
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "q, t, y, i, d: the squares, the reduced radicand, the reciprocal root, the step and the residual"
)]
const fn estimate(q: &Squares) -> f64 {
    // s is in [1, 8); t = s or s/4 lies in [1, 4), exactly.
    let (t, back) = if q.s_hi >= 4.0 {
        (0.25 * q.s_hi, 0.5)
    } else {
        (q.s_hi, 1.0)
    };
    let mut y = 1.0 - 0.125 * t; // within −12.5%..+8.9% of 1/√t on [1, 4)
    let half_t = 0.5 * t; // exact
    let mut i = 0;
    while i < RSQRT_STEPS {
        // Grouped so t/2 is formed once and y² beside it: a shorter
        // dependency chain than left-to-right, the same step.
        y = y * (1.5 - half_t * (y * y));
        i += 1;
    }
    let y = y * back; // ≈ 1/√s: the power-of-two factor is exact
    let r0 = q.s_hi * y;
    let (_, d, _) = residual(r0, q); // S − r0², nearly exact
    r0 + 0.5 * y * d
}

/// The correctly rounded √(a² + b²) for the inputs `hypot` sends here:
/// finite a ≥ b ≥ 0 given as bits, with a ≥ 2⁻⁹⁶⁰, a in [2^k, 2^(k+1))
/// and b ≥ 2^(k − 60). Returns `None` when
/// the estimate isn't confirmed within [`STEPS`] steps, which claim 3
/// shows can't happen; the caller then runs the exact engine.
///
/// # The argument
///
/// Write u = 2⁻⁵³ and S = a² + b² scaled by 2^(−2k).
///
/// 1. **The early return** (in [`hypot`]): if b < 2^(k − 60), then
///    a ≤ √(a² + b²) < a + b²/(2a) < a + 2^(2k − 120)/2^(k + 1) =
///    a + 2^(k − 121), strictly inside the half ulp above a, 2^(k − 53), so
///    the correctly rounded result is a, and it is never a tie.
/// 2. **The scaling is exact, and nothing underflows.** xs = a·2^(−k) is in
///    [1, 2) and ys = b·2^(−k) in [2⁻⁶⁰, 2). Multiplying by a power of two
///    is exact whenever the product is normal, whatever the factor's own
///    exponent: the product's significand is the operand's. So one factor,
///    [`inv_pow2`]`(k)`, serves every k, including k = 1023, where 2⁻¹⁰²³
///    is subnormal but exactly representable; both products are normal.
///    The exact squares (Dekker's product over Veltkamp's split, exact here
///    because the operands are below 2 and their products' error terms lie
///    on granules of at least 2⁻²²⁴, far above the subnormal range) give
///    S = x2h + x2l + y2h + y2l exactly.
/// 3. **r = sqrt(fl(x2h + y2h)) is within two steps of the correctly
///    rounded root c.** With s = fl(x2h + y2h): s = (x2h + y2h)(1 + δ₁) and
///    S = (x2h + y2h)(1 + δ₂), |δ₁|, |δ₂| ≤ u (each low part is at most
///    half an ulp of its head), so |√s − √S| ≤ u(1 + 2u)·√S. Let r lie in
///    [2^e, 2^(e+1)) with ulp 2^(e − 52) = u·2^(e+1). If c is in the same
///    binade, |r − √s| ≤ ulp/2 and |c − √S| ≤ ulp/2, and u√S ≤ ulp·(1 + u),
///    so |r − c| < 2·ulp·(1 + 3u); r − c is a multiple of ulp, so it is at
///    most 2 ulps. If r = 2^e and c lies below it, where the spacing is
///    ulp/2: r = RN(√s) gives √s ≥ 2^e − ulp/4, so |r − √S| ≤ 3·ulp/4 + O(u),
///    and |r − c| ≤ ulp(1 + O(u)): at most 2 steps of ulp/2. The case of c
///    above a power-of-two r is the same-binade case. Each step moves r
///    one representable value toward c, so [`STEPS`] = 2 steps and a
///    final confirmation suffice, and the `None` return is unreachable.
///    (The step-count self-check measures how many are used in practice.)
/// 4. **The filter never decides the wrong sign.** Each midpoint test sums
///    seven exact doubles left to right. The i-th addition rounds its
///    result by at most u times the result's magnitude, which is at most
///    (1 + u)^(i−1)·Σ|tⱼ|; over the six additions the computed sum ŝ is
///    within ((1 + u)⁶ − 1)·Σ|tᵢ| ≤ γ₆·Σ|tᵢ| of the exact s, with
///    γ₆ = 6u/(1 − 6u). The computed magnitude, a sum of nonnegative terms,
///    satisfies M̂ ≥ (1 − u)⁶·Σ|tᵢ| ≥ (1 − 6u)·Σ|tᵢ|. The bound 8u·M̂ is
///    an exact product (no term is below 2⁻¹⁰⁶, so nothing underflows) and
///    8u·(1 − 6u) > γ₆, so |ŝ| > 8u·M̂ implies |ŝ| > |ŝ − s| and s has ŝ's
///    sign. Inside the band the exact accumulator decides.
/// 5. **Ties go to even.** S = m² exactly gives sum zero, which only the
///    exact sign can report (the filter's band contains 0), and the step
///    then goes to whichever of r and its neighbor is even.
/// 6. **The final scaling overflows exactly when the true result does.**
///    The scaled c is in [1, 2√2]; c·2^k with k ≤ 1023 is exact unless
///    c ≥ 2 at k = 1023, where it is ≥ 2¹⁰²⁴ and becomes +∞. Since c is
///    √S rounded with an unbounded exponent, c ≥ 2 there exactly when
///    √S·2¹⁰²³ ≥ (2 − 2⁻⁵³)·2¹⁰²³, IEEE 754-2019's overflow threshold for
///    round-to-nearest (§4.3.1, p. 27). Below k = 1023 nothing overflows,
///    and k ≥ −960 keeps every result normal.
/// 7. **Below 2⁻⁹⁶⁰ the exact engine runs.**
/// 8. **A third square below the residual lattice only breaks ties upward**
///    (`TIE_UP`, used by [`hypot3`]). Every term the midpoint tests sum is
///    a multiple of 2⁻²²⁴: x2h, x2l, and r's exact square halves lie on
///    ulp(xs)² ≥ 2⁻¹⁰⁶ and ulp(r)² ≥ 2⁻¹⁰⁸ granules, y2h and y2l on
///    ulp(ys)² ≥ 2⁻²²⁴ granules (ys ≥ 2⁻⁶⁰ by claim 1), the two-sum parts
///    stay on their inputs' lattice, and r·ulp(r) and the h² terms are
///    power-of-two multiples of 2⁻¹⁰⁵. So each exact midpoint residual
///    d = a² + b² − m² (scaled) is zero or at least 2⁻²²⁴ in magnitude.
///    With a third operand whose scaled square c² lies in (0, 2⁻⁹⁰⁰), the
///    full residual d + c² has d's sign whenever d ≠ 0, and is positive
///    when d = 0. Reading an exact zero as positive therefore decides
///    √(a² + b² + c²) correctly, the estimate is unmoved (c² shifts the
///    root by under 2⁻⁹⁰⁰), and no tie can occur: d = −c² is impossible,
///    since 0 < c² < 2⁻²²⁴.
///
/// The midpoint test itself: for m = r + h with h half an ulp of r,
/// m² = r² + 2rh + h², where r² = r2h + r2l exactly, 2rh = r·ulp(r) and h²
/// are power-of-two multiples, so S − m² is an exact sum of doubles; the
/// head difference s − r2h is exact by Sterbenz's lemma, since r² and s
/// are within a factor (1 ± 8u) of each other.
#[inline]
const fn hypot_fast(ab: u64, bb: u64, k: i64) -> Option<f64> {
    hypot_fast_counted::<false>(ab, bb, k).0
}

/// [`hypot_fast`], also returning how many correction steps it took (the
/// step-count self-check reads it). `TIE_UP` is `hypot3`'s claim 8: the
/// decision covers a² + b² + c² for a strictly positive c² below the
/// residual lattice, which the midpoint tests see only as an exact zero
/// turned positive.
#[inline]
pub(super) const fn hypot_fast_counted<const TIE_UP: bool>(
    ab: u64,
    bb: u64,
    k: i64,
) -> (Option<f64>, u32) {
    let scale = inv_pow2(k);
    let xs = f64::from_bits(ab) * scale;
    let ys = f64::from_bits(bb) * scale;
    let (x2h, x2l) = two_product(xs, xs);
    let (y2h, y2l) = two_product(ys, ys);
    let (s_hi, s_err) = two_sum(x2h, y2h);
    let q = Squares {
        s_hi,
        s_err,
        x2l,
        y2l,
    };
    let mut r = estimate(&q);
    let mut i = 0;
    while i < STEPS {
        match position_with::<TIE_UP>(r, &q) {
            Step::Up => r = f64::from_bits(r.to_bits() + 1),
            Step::Down => r = f64::from_bits(r.to_bits() - 1),
            Step::Here => return (Some(r * pow2(k)), i),
        }
        i += 1;
    }
    if matches!(position_with::<TIE_UP>(r, &q), Step::Here) {
        (Some(r * pow2(k)), STEPS)
    } else {
        (None, STEPS + 1)
    }
}

/// The exact engine for two arguments, kept out of line.
#[cold]
#[inline(never)]
const fn hypot_accurate(x: f64, y: f64) -> f64 {
    hypot_engine(&[x, y])
}

// ===========================================================================
// The public functions
// ===========================================================================

/// The Euclidean distance √(x² + y²), correctly rounded, never negative.
///
/// This is IEEE 754-2019 `hypot` (§9.2, pp. 59-60; §9.2.1, p. 62) and
/// C23's (N3220 §7.12.7.4, p. 257; F.10.4.4, p. 530): an infinite operand
/// gives +∞ even when the other is NaN; any remaining NaN gives the
/// canonical NaN; `hypot(x, ±0)` is |x| exactly; `hypot(±0, ±0)` is +0;
/// and a finite result is the exact root rounded once, to nearest with
/// ties to even, overflowing to +∞ past IEEE's threshold
/// (`hypot(MAX, MAX)`). Symmetric in its arguments and in their signs,
/// bit for bit, and identical to `hypotn(&[x, y])`.
#[must_use]
#[inline]
pub const fn hypot(x: f64, y: f64) -> f64 {
    let (xm, ym) = (x.to_bits() & !SIGN_MASK, y.to_bits() & !SIGN_MASK);
    if xm >= EXP_MASK || ym >= EXP_MASK {
        return hypot_accurate(x, y); // an infinity or a NaN: the engine's rules
    }
    // For finite magnitudes the bit patterns order like the values.
    let (ab, bb) = if xm >= ym { (xm, ym) } else { (ym, xm) };
    if ab < FAST_MIN_BITS {
        return hypot_accurate(x, y); // a < 2^-960, zeros included
    }
    #[allow(clippy::cast_possible_wrap)] // the field is 63..=2046
    let k = (ab >> 52) as i64 - 1023;
    // b < 2^(k - 60): the result is a (claim 1 at hypot_fast). k - 60 + 1023
    // is at least 3, so the bound is a normal power of two.
    #[allow(clippy::cast_sign_loss)]
    if bb < ((k - EARLY_GAP + 1023) as u64) << 52 {
        return f64::from_bits(ab);
    }
    match hypot_fast(ab, bb, k) {
        Some(r) => r,
        None => hypot_accurate(x, y),
    }
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
#[allow(
    clippy::many_single_char_names,
    reason = "the self-checks use the module doc's notation: a, b, x, y, m, n, z, q, r, s, t"
)]
mod tests {
    use super::{
        EARLY_GAP, FAST_MIN_BITS, Squares, exact_sign, hypot_accurate, hypot_fast_counted,
    };
    use super::{EXP_MASK, FRAC_MASK, U, sign_of_sum, two_product, two_sum};

    /// A fixed `SplitMix64` stream.
    fn draws(seed: u64) -> impl FnMut() -> u64 {
        let mut state = seed;
        move || {
            state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
    }

    /// The fast path on (a, b), a ≥ b ≥ 0 finite, if `hypot` would send it
    /// there: the result and its step count.
    fn fast(a: f64, b: f64) -> Option<(Option<f64>, u32)> {
        let (ab, bb) = (a.to_bits(), b.to_bits());
        if ab < FAST_MIN_BITS {
            return None;
        }
        let k = i64::try_from(ab >> 52).expect("field") - 1023;
        let gap = u64::try_from(k - EARLY_GAP + 1023).expect("bound");
        if bb < gap << 52 {
            return None;
        }
        Some(hypot_fast_counted::<false>(ab, bb, k))
    }

    /// Pythagorean ties (2mn, m² − n², m² + n²) with the hypotenuse odd in
    /// [2⁵³, 2⁵⁴): every one is an exact midpoint.
    fn tie(next: &mut impl FnMut() -> u64) -> Option<(f64, f64)> {
        let m = (1_u64 << 26) + next() % ((1 << 26) * 4 / 10);
        let n = 1 + next() % m;
        let z = m * m + n * n;
        if z & 1 == 0 || !(1 << 53..1 << 54).contains(&z) {
            return None;
        }
        #[allow(
            clippy::cast_precision_loss,
            reason = "both legs are below 2^54 and even or exact"
        )]
        let (x, y) = ((2 * m * n) as f64, (m * m - n * n) as f64);
        Some(if x >= y { (x, y) } else { (y, x) })
    }

    /// Claim 3 in practice: the estimate is confirmed within the allowed
    /// steps on random pairs, close pairs, ties and their neighbors, and the
    /// result always equals the exact engine's. (A run on this seed counted
    /// 238,560 inputs confirmed with no step, 4 with one, and none with two.)
    #[test]
    fn hypot_fast_estimate_is_confirmed_within_its_steps() {
        let mut next = draws(0x4859_0001);
        let mut most = 0;
        let mut counts = [0_u32; 4];
        let mut checked = 0;
        for i in 0..400_000_u32 {
            let (a, b) = match i % 4 {
                0 => {
                    // Random magnitudes with exponents at most 60 apart.
                    let xb = 0x0400_0000_0000_0000 + next() % 0x7800_0000_0000_0000;
                    let yb = xb - (next() % (60 << 52)).min(xb - 1);
                    (f64::from_bits(xb), f64::from_bits(yb))
                }
                1 => {
                    let x = f64::from_bits((next() & FRAC_MASK) | 0x3FF0_0000_0000_0000);
                    #[allow(clippy::cast_precision_loss, reason = "a 20-bit draw")]
                    let y = x * (1.0 - (next() >> 44) as f64 * U);
                    (x, y)
                }
                2 => match tie(&mut next) {
                    Some(p) => p,
                    None => continue,
                },
                _ => match tie(&mut next) {
                    Some((x, y)) => (x, f64::from_bits(y.to_bits() + 1)),
                    None => continue,
                },
            };
            if let Some((r, steps)) = fast(a, b) {
                checked += 1;
                let want = hypot_accurate(a, b);
                assert_eq!(
                    r.map(f64::to_bits),
                    Some(want.to_bits()),
                    "hypot({a:e}, {b:e})"
                );
                most = most.max(steps);
                counts[steps as usize] += 1;
            }
        }
        assert!(checked > 200_000, "too few fast-path inputs: {checked}");
        assert!(most <= super::STEPS, "{most} steps used");
        assert_eq!(counts[3], 0, "the estimate fell back to the exact engine");
    }

    /// Claim 4: on near-midpoint sums the filter never decides a sign the
    /// exact accumulator contradicts. The terms are built as `position`
    /// builds them, from the estimate's neighbors near Pythagorean ties
    /// (where S − m² is tiny or zero) and from random pairs.
    #[test]
    fn hypot_filter_never_decides_the_wrong_sign() {
        let mut next = draws(0x4859_0002);
        let mut decided = 0;
        let mut cases = 0;
        while cases < 1_000_000 {
            let (a, b) = if cases % 2 == 0 {
                match tie(&mut next) {
                    Some((x, y)) => {
                        let jiggle = next() % 3;
                        (x, f64::from_bits(y.to_bits() + jiggle - 1))
                    }
                    None => continue,
                }
            } else {
                let x = f64::from_bits((next() & FRAC_MASK) | 0x3FF0_0000_0000_0000);
                let y = f64::from_bits((next() & FRAC_MASK) | 0x3FE0_0000_0000_0000);
                (x, y)
            };
            // Scale to [1, 2) as hypot_fast does: the ties are integers.
            let k = i64::try_from(a.to_bits() >> 52).expect("field") - 1023;
            let s = f64::from_bits(u64::try_from(1023 - k).expect("scale") << 52);
            let (xs, ys) = (a * s, b * s);
            let (x2h, x2l) = two_product(xs, xs);
            let (y2h, y2l) = two_product(ys, ys);
            let (s_hi, s_err) = two_sum(x2h, y2h);
            let q = Squares {
                s_hi,
                s_err,
                x2l,
                y2l,
            };
            let r0 = super::estimate(&q);
            for r in [
                f64::from_bits(r0.to_bits() - 1),
                r0,
                f64::from_bits(r0.to_bits() + 1),
            ] {
                let (t, base, mag) = super::residual(r, &q);
                let ulp = f64::from_bits(r.to_bits() & EXP_MASK) * (2.0 * U);
                let h = 0.5 * ulp;
                for (u, v) in [(-(r * ulp), -(h * h)), (r * (2.0 * h), -(h * h))] {
                    let terms = [t[0], t[1], t[2], t[3], t[4], u, v];
                    let got = sign_of_sum(base, mag, &terms);
                    let exact = exact_sign(&terms);
                    assert_eq!(got, exact, "sign at r = {r:e} for hypot({a:e}, {b:e})");
                    let sum = base + u + v;
                    let mag2 = mag + u.abs() + v.abs();
                    if sum.abs() > super::FILTER_C * U * mag2 {
                        decided += 1;
                    }
                    cases += 1;
                }
            }
        }
        assert!(
            decided > cases / 2,
            "the filter decided only {decided} of {cases}"
        );
    }

    /// Claim 5 at a binade edge: for x² + y² just below the square of
    /// 2 − 2⁻⁵³, the midpoint under 2 (the gap below 2 is half the gap
    /// above), an estimate of 2 must move down and 2 − 2⁻⁵² must stay.
    /// Route A's estimate approaches the root from below, so `hypot` itself
    /// essentially never presents 2 here; the midpoint test is checked
    /// directly. The pairs are built in exact rational arithmetic.
    #[test]
    #[allow(clippy::too_many_lines, reason = "the 120 constructed pairs")]
    fn hypot_position_halves_the_gap_below_a_power_of_two() {
        let cases: [(u64, u64); 120] = [
            (0x3FFF_FFFF_FFFF_FFFF, 0x3E56_A09E_667F_3BCC),
            (0x3FFF_FFFF_FFFF_FFFE, 0x3E63_988E_1409_212E),
            (0x3FFF_FFFF_FFFF_FFFD, 0x3E69_4C58_3ADA_5B51),
            (0x3FFF_FFFF_FFFF_FFFC, 0x3E6D_EEEA_1168_3F48),
            (0x3FFF_FFFF_FFFF_FFFB, 0x3E70_F876_CCDF_6CD8),
            (0x3FFF_FFFF_FFFF_FFFA, 0x3E72_C2FC_5954_56A5),
            (0x3FFF_FFFF_FFFF_FFF9, 0x3E74_6565_5F12_2FF5),
            (0x3FFF_FFFF_FFFF_FFF8, 0x3E75_E8AD_D236_A58D),
            (0x3FFF_FFFF_FFFF_FFF7, 0x3E77_52E5_0DB3_A39F),
            (0x3FFF_FFFF_FFFF_FFF6, 0x3E78_A85C_24F7_0657),
            (0x3FFF_FFFF_FFFF_FFF5, 0x3E79_EC47_4A26_1261),
            (0x3FFF_FFFF_FFFF_FFF4, 0x3E7B_211B_1C70_D020),
            (0x3FFF_FFFF_FFFF_FFF3, 0x3E7C_48C6_001F_0ABC),
            (0x3FFF_FFFF_FFFF_FFF2, 0x3E7D_64D5_1E0D_B1C2),
            (0x3FFF_FFFF_FFFF_FFF1, 0x3E7E_768D_399D_C46B),
            (0x3FFF_FFFF_FFFF_FFF0, 0x3E7F_7EFB_EB8D_4F0D),
            (0x3FFF_FFFF_FFFF_FFEF, 0x3E80_3F81_F636_B809),
            (0x3FFF_FFFF_FFFF_FFEE, 0x3E80_BBB3_07AC_AFD8),
            (0x3FFF_FFFF_FFFF_FFED, 0x3E81_3463_FA37_014B),
            (0x3FFF_FFFF_FFFF_FFEC, 0x3E81_A9DC_8F6D_F100),
            (0x3FFF_FFFF_FFFF_FFEB, 0x3E82_1C5B_70D9_F820),
            (0x3FFF_FFFF_FFFF_FFEA, 0x3E82_8C17_B933_7830),
            (0x3FFF_FFFF_FFFF_FFE9, 0x3E82_F942_2C23_C47A),
            (0x3FFF_FFFF_FFFF_FFE8, 0x3E83_6406_3044_5301),
            (0x3FFF_FFFF_FFFF_FFE7, 0x3E83_CC8A_99AF_544F),
            (0x3FFF_FFFF_FFFF_FFE6, 0x3E84_32F2_4FB0_1C76),
            (0x3FFF_FFFF_FFFF_FFE5, 0x3E84_975C_D576_8083),
            (0x3FFF_FFFF_FFFF_FFE4, 0x3E84_F9E6_BBC4_ECAE),
            (0x3FFF_FFFF_FFFF_FFE3, 0x3E85_5AAA_002A_9D55),
            (0x3FFF_FFFF_FFFF_FFE2, 0x3E85_B9BE_5D52_A9D4),
            (0x3FFF_FFFF_FFFF_FFE1, 0x3E86_1739_8F2A_AA42),
            (0x3FFF_FFFF_FFFF_FFE0, 0x3E86_732F_8D0E_2F71),
            (0x3FFF_FFFF_FFFF_FFDF, 0x3E86_CDB2_BBB2_12E5),
            (0x3FFF_FFFF_FFFF_FFDE, 0x3E87_26D4_1832_A0B7),
            (0x3FFF_FFFF_FFFF_FFDD, 0x3E87_7EA3_5D63_2E3C),
            (0x3FFF_FFFF_FFFF_FFDC, 0x3E87_D52F_2448_09E2),
            (0x3FFF_FFFF_FFFF_FFDB, 0x3E88_2A85_0079_4E64),
            (0x3FFF_FFFF_FFFF_FFDA, 0x3E88_7EB1_990B_6972),
            (0x3FFF_FFFF_FFFF_FFD9, 0x3E88_D1C0_BE7F_20A4),
            (0x3FFF_FFFF_FFFF_FFD8, 0x3E89_23BD_7E25_1644),
            (0x3FFF_FFFF_FFFF_FFD7, 0x3E89_74B2_334F_233D),
            (0x3FFF_FFFF_FFFF_FFD6, 0x3E89_C4A8_969B_706E),
            (0x3FFF_FFFF_FFFF_FFD5, 0x3E8A_13A9_CB99_6647),
            (0x3FFF_FFFF_FFFF_FFD4, 0x3E8A_61BE_6CFE_C98D),
            (0x3FFF_FFFF_FFFF_FFD3, 0x3E8A_AEEE_979B_482E),
            (0x3FFF_FFFF_FFFF_FFD2, 0x3E8A_FB41_F432_0024),
            (0x3FFF_FFFF_FFFF_FFD1, 0x3E8B_46BF_C05A_EB7F),
            (0x3FFF_FFFF_FFFF_FFD0, 0x3E8B_916E_D689_64E1),
            (0x3FFF_FFFF_FFFF_FFCF, 0x3E8B_DB55_B550_FDB1),
            (0x3FFF_FFFF_FFFF_FFCE, 0x3E8C_247A_85FE_81EF),
            (0x3FFF_FFFF_FFFF_FFCD, 0x3E8C_6CE3_2298_2A33),
            (0x3FFF_FFFF_FFFF_FFCC, 0x3E8C_B495_1B55_8D0B),
            (0x3FFF_FFFF_FFFF_FFCB, 0x3E8C_FB95_BB9D_CC00),
            (0x3FFF_FFFF_FFFF_FFCA, 0x3E8D_41EA_0E98_AF84),
            (0x3FFF_FFFF_FFFF_FFC9, 0x3E8D_8796_E35D_DBA5),
            (0x3FFF_FFFF_FFFF_FFC8, 0x3E8D_CCA0_D0CB_F3FA),
            (0x3FFF_FFFF_FFFF_FFC7, 0x3E8E_110C_3910_5FA1),
            (0x3FFF_FFFF_FFFF_FFC6, 0x3E8E_54DD_4CE7_5F10),
            (0x3FFF_FFFF_FFFF_FFC5, 0x3E8E_9818_0E9B_47E3),
            (0x3FFF_FFFF_FFFF_FFC4, 0x3E8E_DAC0_54C8_F93D),
            (0x3FFF_FFFF_FFFF_FFC3, 0x3E8F_1CD9_CCEE_F22A),
            (0x3FFF_FFFF_FFFF_FFC2, 0x3E8F_5E67_FDCB_DF34),
            (0x3FFF_FFFF_FFFF_FFC1, 0x3E8F_9F6E_4990_F217),
            (0x3FFF_FFFF_FFFF_FFC0, 0x3E8F_DFEF_EFEB_E3C5),
            (0x3FFF_FFFF_FFFF_FFBF, 0x3E90_0FF8_07F6_0DE2),
            (0x3FFF_FFFF_FFFF_FFBE, 0x3E90_2FB8_D4E3_0F3F),
            (0x3FFF_FFFF_FFFF_FFBD, 0x3E90_4F3B_D03C_0A5B),
            (0x3FFF_FFFF_FFFF_FFBC, 0x3E90_6E82_5DA8_FC22),
            (0x3FFF_FFFF_FFFF_FFBB, 0x3E90_8D8D_D3B1_D9A1),
            (0x3FFF_FFFF_FFFF_FFBA, 0x3E90_AC5F_7C69_A3BF),
            (0x3FFF_FFFF_FFFF_FFB9, 0x3E90_CAF8_960E_7103),
            (0x3FFF_FFFF_FFFF_FFB8, 0x3E90_E95A_539F_4922),
            (0x3FFF_FFFF_FFFF_FFB7, 0x3E91_0785_DD68_9A1E),
            (0x3FFF_FFFF_FFFF_FFB6, 0x3E91_257C_5187_FCFE),
            (0x3FFF_FFFF_FFFF_FFB5, 0x3E91_433E_C467_EFF0),
            (0x3FFF_FFFF_FFFF_FFB4, 0x3E91_60CE_4134_1D69),
            (0x3FFF_FFFF_FFFF_FFB3, 0x3E91_7E2B_CA46_BAAE),
            (0x3FFF_FFFF_FFFF_FFB2, 0x3E91_9B58_598F_7C94),
            (0x3FFF_FFFF_FFFF_FFB1, 0x3E91_B854_E0F4_9695),
            (0x3FFF_FFFF_FFFF_FFB0, 0x3E91_D522_4AAE_2ED6),
            (0x3FFF_FFFF_FFFF_FFAF, 0x3E91_F1C1_799C_A8F3),
            (0x3FFF_FFFF_FFFF_FFAE, 0x3E92_0E33_499A_219D),
            (0x3FFF_FFFF_FFFF_FFAD, 0x3E92_2A78_8FC7_6DD9),
            (0x3FFF_FFFF_FFFF_FFAC, 0x3E92_4692_1AD4_EA3C),
            (0x3FFF_FFFF_FFFF_FFAB, 0x3E92_6280_B347_6089),
            (0x3FFF_FFFF_FFFF_FFAA, 0x3E92_7E45_1BB9_44B6),
            (0x3FFF_FFFF_FFFF_FFA9, 0x3E92_99E0_1118_8568),
            (0x3FFF_FFFF_FFFF_FFA8, 0x3E92_B552_4AE1_2780),
            (0x3FFF_FFFF_FFFF_FFA7, 0x3E92_D09C_7B54_E031),
            (0x3FFF_FFFF_FFFF_FFA6, 0x3E92_EBBF_4FAF_DD3D),
            (0x3FFF_FFFF_FFFF_FFA5, 0x3E93_06BB_705A_E7B5),
            (0x3FFF_FFFF_FFFF_FFA4, 0x3E93_2191_811B_0A32),
            (0x3FFF_FFFF_FFFF_FFA3, 0x3E93_3C42_213E_E0BB),
            (0x3FFF_FFFF_FFFF_FFA2, 0x3E93_56CD_EBC9_B5D3),
            (0x3FFF_FFFF_FFFF_FFA1, 0x3E93_7135_779C_8DBC),
            (0x3FFF_FFFF_FFFF_FFA0, 0x3E93_8B79_579D_3E9B),
            (0x3FFF_FFFF_FFFF_FF9F, 0x3E93_A59A_1ADB_B248),
            (0x3FFF_FFFF_FFFF_FF9E, 0x3E93_BF98_4CB5_6C68),
            (0x3FFF_FFFF_FFFF_FF9D, 0x3E93_D974_74F7_6DE2),
            (0x3FFF_FFFF_FFFF_FF9C, 0x3E93_F32F_17FE_8CF4),
            (0x3FFF_FFFF_FFFF_FF9B, 0x3E94_0CC8_B6D6_57B1),
            (0x3FFF_FFFF_FFFF_FF9A, 0x3E94_2641_CF56_9561),
            (0x3FFF_FFFF_FFFF_FF99, 0x3E94_3F9A_DC3F_79BD),
            (0x3FFF_FFFF_FFFF_FF98, 0x3E94_58D4_5554_9C09),
            (0x3FFF_FFFF_FFFF_FF97, 0x3E94_71EE_AF76_C2B5),
            (0x3FFF_FFFF_FFFF_FF96, 0x3E94_8AEA_5CBC_934D),
            (0x3FFF_FFFF_FFFF_FF95, 0x3E94_A3C7_CC8A_3578),
            (0x3FFF_FFFF_FFFF_FF94, 0x3E94_BC87_6BA7_F6DA),
            (0x3FFF_FFFF_FFFF_FF93, 0x3E94_D529_A457_FCE9),
            (0x3FFF_FFFF_FFFF_FF92, 0x3E94_EDAE_DE6B_10EC),
            (0x3FFF_FFFF_FFFF_FF91, 0x3E95_0617_7F54_91A8),
            (0x3FFF_FFFF_FFFF_FF90, 0x3E95_1E63_EA3D_959D),
            (0x3FFF_FFFF_FFFF_FF8F, 0x3E95_3694_8017_47FC),
            (0x3FFF_FFFF_FFFF_FF8E, 0x3E95_4EA9_9FAC_89FC),
            (0x3FFF_FFFF_FFFF_FF8D, 0x3E95_66A3_A5B2_E19E),
            (0x3FFF_FFFF_FFFF_FF8C, 0x3E95_7E82_ECDA_BE79),
            (0x3FFF_FFFF_FFFF_FF8B, 0x3E95_9647_CDDF_1C91),
            (0x3FFF_FFFF_FFFF_FF8A, 0x3E95_ADF2_9F94_8CE6),
            (0x3FFF_FFFF_FFFF_FF89, 0x3E95_C583_B6F7_AAEF),
            (0x3FFF_FFFF_FFFF_FF88, 0x3E95_DCFB_673B_05CA),
        ];
        for (x, y) in cases {
            let (xs, ys) = (f64::from_bits(x), f64::from_bits(y));
            let (x2h, x2l) = two_product(xs, xs);
            let (y2h, y2l) = two_product(ys, ys);
            let (s_hi, s_err) = two_sum(x2h, y2h);
            let q = Squares {
                s_hi,
                s_err,
                x2l,
                y2l,
            };
            assert!(
                matches!(super::position_with::<false>(2.0, &q), super::Step::Down),
                "{x:#x}"
            );
            let below = f64::from_bits(0x3FFF_FFFF_FFFF_FFFF);
            assert!(
                matches!(super::position_with::<false>(below, &q), super::Step::Here),
                "{x:#x}"
            );
        }
    }
}
