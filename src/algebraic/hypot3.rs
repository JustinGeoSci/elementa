// src/algebraic/hypot3.rs

//! The three-square fast route for `hypot3`, and the public `hypot3` and
//! `hypotn` dispatch. The exact engine, the two-square fast route, and the
//! shared helpers live in the sibling `hypot` module, whose module
//! documentation carries the argument for correct rounding that both
//! routes rest on; the three-square route's own argument is written as
//! claims 1 through 8 at `hypot3_fast` and on [`hypot3`] below. Splitting
//! the routes across two modules changes no operation and no returned
//! bit; it keeps each route's code in its own compilation unit.

use super::hypot::{
    EARLY_GAP, FAST_MIN_BITS, RSQRT_STEPS, Step, U, add_term, hypot, hypot_engine,
    hypot_fast_counted, inv_pow2, pow2,
};
use crate::arith::dd::Dd;
use crate::arith::eft::{two_product, two_sum};
use crate::arith::ziv::round_dd;
use crate::primitives::exact::Exact;
use crate::primitives::repr::{CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK};

// ===========================================================================
// hypot3's fast path: the same route over three exact squares
// ===========================================================================

/// The filter's factor for the three-term residual, whose sign tests sum
/// nine terms, eight additions: claim 4 at [`hypot3_fast`] needs
/// C > 8/((1 − 8u)(1 − u)⁸), so 16 holds with room to spare.
const FILTER_C3: f64 = 16.0;

/// The correction steps the three-term route allows: the head sum rounds
/// twice, so the bound at a binade edge is four steps of half an ulp
/// (claim 3 at [`hypot3_fast`]).
const STEPS3: u32 = 4;

/// Below this scaled magnitude the smallest operand's square needs no
/// exact pieces: zs < 2⁻⁴⁵⁰ keeps zs² below 2⁻⁹⁰⁰, under the residual
/// lattice, so it can only break exact ties upward (claim 8 at
/// `hypot_fast`), and the two-term route decides.
const TIE_MIN: f64 = pow2(-450);

/// The sign (−1, 0 or 1) of the exact sum of the nine terms: the filter of
/// claim 4 at [`hypot3_fast`] with [`FILTER_C3`], then, inside its band,
/// the exact accumulator. `base` and `mag` carry the left-to-right sum of
/// the seven shared terms and of their magnitudes.
#[inline]
const fn sign_of_sum3(base: f64, mag: f64, t: &[f64; 9]) -> i32 {
    let sum = base + t[7] + t[8];
    let mag = mag + t[7].abs() + t[8].abs();
    let bound = FILTER_C3 * U * mag; // a power-of-two product: exact
    if sum > bound {
        return 1;
    }
    if sum < -bound {
        return -1;
    }
    exact_sign3(t)
}

/// The exact sign of the sum of nine doubles, by the exact accumulator.
/// Reached only inside the filter's band, which holds every exact tie.
#[cold]
#[inline(never)]
const fn exact_sign3(t: &[f64; 9]) -> i32 {
    let mut acc = Exact::zero();
    let mut i = 0;
    while i < 9 {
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

/// The exact squares of the three scaled magnitudes and their rounded head
/// sum: with (s1, e1) = `two_sum`(x2h, y2h) and (`s_hi`, e2) =
/// `two_sum`(s1, z2h), S = `s_hi` + e1 + e2 + x2l + y2l + z2l exactly.
struct Squares3 {
    s_hi: f64,
    lows: [f64; 5],
}

/// The seven terms of S − r² = d0 + e1 + e2 + x2l + y2l + z2l − r2l, all
/// exact doubles, with d0 = `s_hi` − r2h exact by Sterbenz's lemma (r² is
/// within a few ulps of `s_hi`, claim 3 at [`hypot3_fast`]), and their
/// left-to-right sum and magnitude.
#[inline]
const fn residual3(r: f64, q: &Squares3) -> ([f64; 7], f64, f64) {
    let (r2h, r2l) = two_product(r, r);
    let l = &q.lows;
    let t = [q.s_hi - r2h, l[0], l[1], l[2], l[3], l[4], -r2l];
    let sum = t[0] + t[1] + t[2] + t[3] + t[4] + t[5] + t[6];
    let mag =
        t[0].abs() + t[1].abs() + t[2].abs() + t[3].abs() + t[4].abs() + t[5].abs() + t[6].abs();
    (t, sum, mag)
}

/// `position_with` over the three-term residual: which way, if any, r
/// must move, ties to the even neighbor. All three squares are exact here,
/// so there is no `TIE_UP` variant.
#[inline]
const fn position3(r: f64, q: &Squares3) -> Step {
    let (t, base, mag) = residual3(r, q);
    let bits = r.to_bits();
    // ulp(r) = 2^(e − 52) for r in [2^e, 2^(e+1)); h is half of it.
    let ulp = f64::from_bits(bits & EXP_MASK) * (2.0 * U);
    let h = 0.5 * ulp;
    let odd = bits & 1 != 0;
    // S − (r + h)² = (S − r²) − 2rh − h², with 2rh = r·ulp and h² exact
    // power-of-two multiples.
    let up = sign_of_sum3(
        base,
        mag,
        &[
            t[0],
            t[1],
            t[2],
            t[3],
            t[4],
            t[5],
            t[6],
            -(r * ulp),
            -(h * h),
        ],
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
    let dn = sign_of_sum3(
        base,
        mag,
        &[
            t[0],
            t[1],
            t[2],
            t[3],
            t[4],
            t[5],
            t[6],
            r * (2.0 * h_lo),
            -(h_lo * h_lo),
        ],
    );
    if dn < 0 || (dn == 0 && odd) {
        return Step::Down;
    }
    Step::Here
}

/// Route A's estimate of √S over three squares. `s_hi` lies in [1, 12):
/// xs² rounds to at least 1, and three squares of scaled values below 2
/// sum to under 12, so the same two-way reduction lands t = `s_hi` or
/// `s_hi`/4 in [1, 4), where the starting guess 1 − t/8 is within
/// −12.5%..+8.9% of 1/√t; four Newton steps and one residual correction on
/// the exact squares follow, as `estimate`.
#[allow(
    clippy::many_single_char_names,
    reason = "q, t, y, i, d: the squares, the reduced radicand, the reciprocal root, the step and the residual"
)]
const fn estimate3(q: &Squares3) -> f64 {
    let (t, back) = if q.s_hi >= 4.0 {
        (0.25 * q.s_hi, 0.5)
    } else {
        (q.s_hi, 1.0)
    };
    let mut y = 1.0 - 0.125 * t;
    let mut i = 0;
    while i < RSQRT_STEPS {
        y = y * (1.5 - 0.5 * t * y * y);
        i += 1;
    }
    let y = y * back; // ≈ 1/√s_hi: the power-of-two factor is exact
    let r0 = q.s_hi * y;
    let (_, d, _) = residual3(r0, q); // S − r0², nearly exact
    r0 + 0.5 * y * d
}

/// The correctly rounded √(a² + b² + c²) for the inputs [`hypot3`] sends
/// here: finite a ≥ b ≥ c > 0 given as bits, with a ≥ 2⁻⁹⁶⁰, a in
/// [2^k, 2^(k+1)), b ≥ 2^(k − 60), and c scaling to zs ≥ 2⁻⁴⁵⁰. Returns
/// `None` when the estimate isn't confirmed within [`STEPS3`] steps, which
/// claim 3 shows can't happen; the caller then runs the exact engine.
///
/// # The argument
///
/// The claims of `hypot_fast` carry over; what differs is restated here,
/// with u = 2⁻⁵³ and S = a² + b² + c² scaled by 2^(−2k).
///
/// 1. **The early return and the dispatch** (in [`hypot3`]): if b and c
///    are both below 2^(k − 60), then a ≤ √S·2^k < a + (b² + c²)/(2a) <
///    a + 2·2^(2k − 120)/2^(k + 1) = a + 2^(k − 120), strictly inside the
///    half ulp above a, so the correctly rounded result is a and no tie
///    occurs. A zero c defers to [`hypot`]'s own dispatch, and zs < 2⁻⁴⁵⁰
///    takes the two-term route under claim 8 at `hypot_fast`. Here,
///    then, b ≥ 2^(k − 60) and zs ≥ 2⁻⁴⁵⁰.
/// 2. **The scaling is exact, and the squares are exact.** As claim 2 at
///    `hypot_fast`, xs is in [1, 2) and ys in [2⁻⁶⁰, 2); zs is in
///    [2⁻⁴⁵⁰, 2), and its intermediate c·2^(−k₁) equals zs·2^(k₂) with
///    k₂ in [−480, 512], at least 2⁻⁹³⁰: normal, so both factors are
///    exact. Dekker's product is exact for all three squares: the error
///    terms lie on granules of at least ulp(zs)² ≥ (2⁻⁵⁰³)² = 2⁻¹⁰⁰⁶,
///    far above the subnormal range. The two two-sums are exact, so
///    `S = s_hi + e1 + e2 + x2l + y2l + z2l` exactly.
/// 3. **r is within [`STEPS3`] steps of the correctly rounded root c.**
///    The head sum rounds twice: `s_hi = fl(fl(x2h + y2h) + z2h)` is within
///    (2u + u²) of the exact head sum H relatively, all terms being
///    nonnegative, and |S − H| ≤ u·H (each low part is at most half an
///    ulp of its head), so |`s_hi` − S| ≤ 3u(1 + 2u)·S and |√`s_hi` − √S| ≤
///    (3u/2)(1 + 3u)·√S. In r's binade [2^e, 2^(e+1)), with ulp =
///    2^(e − 52): u·√S < ulp, so treating r as the rounding of √`s_hi`,
///    |r − c| ≤ ulp/2 + ulp/2 + (3/2)·ulp·(1 + 3u) < 2.5·ulp·(1 + 3u), a
///    multiple of ulp below 3: at most 2 steps. At a binade edge, where
///    the gap below 2^e is ulp/2, the same bound gives |r − c| ≤ ulp/4 +
///    (3/2)·ulp·(1 + 3u) + ulp/4 ≤ 2·ulp·(1 + 3u), a multiple of ulp/2
///    not above 4 steps. [`STEPS3`] = 4 and a final confirmation
///    therefore suffice, and the `None` return is unreachable. (The
///    step-count self-check measures how many are used in practice.)
/// 4. **The filter never decides the wrong sign.** The nine-term sign test
///    makes eight additions, so the computed sum is within γ₈·Σ|tᵢ| of
///    the exact one, γ₈ = 8u/(1 − 8u), and the computed magnitude M̂ is at
///    least (1 − u)⁸·Σ|tᵢ|. The bound 16u·M̂ is an exact product (16u is
///    a power of two, and M̂ ≥ |r·ulp(r)| ≥ 2⁻⁵³ keeps it normal), and
///    16u·(1 − u)⁸ > γ₈, so a sum beyond the bound has the exact sum's
///    sign. Inside the band the exact accumulator decides, its terms all
///    doubles, so every shift stays in range.
/// 5. **Ties go to even**, as claim 5 at `hypot_fast`: Pythagorean
///    quadruples a² + b² + c² = d² with d odd in [2⁵³, 2⁵⁴) land S exactly
///    on a midpoint, and d can be 1 or 3 (mod 4), so both directions
///    occur; the tests pin both.
/// 6. **The final scaling overflows exactly when the true result does**,
///    as claim 6 at `hypot_fast`, with the scaled root now in
///    [1, √12): at k = 1023 the product r·2^k reaches the infinity
///    exactly when the unbounded rounding is at least 2, IEEE 754-2019's
///    overflow threshold; below k = 1023 the product is exact, and
///    k ≥ −960 keeps every result normal.
/// 7. **Below 2⁻⁹⁶⁰ the exact engine runs.**
#[inline]
const fn hypot3_fast(ab: u64, bb: u64, cb: u64, k: i64) -> Option<f64> {
    hypot3_fast_counted(ab, bb, cb, k).0
}

/// [`hypot3_fast`], also returning how many correction steps it took (the
/// step-count self-check reads it).
#[inline]
const fn hypot3_fast_counted(ab: u64, bb: u64, cb: u64, k: i64) -> (Option<f64>, u32) {
    let k1 = k / 2;
    let k2 = k - k1;
    let (s1, s2) = (pow2(-k1), pow2(-k2));
    let xs = f64::from_bits(ab) * s1 * s2;
    let ys = f64::from_bits(bb) * s1 * s2;
    let zs = f64::from_bits(cb) * s1 * s2;
    let (x2h, x2l) = two_product(xs, xs);
    let (y2h, y2l) = two_product(ys, ys);
    let (z2h, z2l) = two_product(zs, zs);
    let (s1h, e1) = two_sum(x2h, y2h);
    let (s_hi, e2) = two_sum(s1h, z2h);
    let q = Squares3 {
        s_hi,
        lows: [e1, e2, x2l, y2l, z2l],
    };
    let mut r = estimate3(&q);
    let mut i = 0;
    while i < STEPS3 {
        match position3(r, &q) {
            Step::Up => r = f64::from_bits(r.to_bits() + 1),
            Step::Down => r = f64::from_bits(r.to_bits() - 1),
            Step::Here => return (Some(r * pow2(k)), i),
        }
        i += 1;
    }
    if matches!(position3(r, &q), Step::Here) {
        (Some(r * pow2(k)), STEPS3)
    } else {
        (None, STEPS3 + 1)
    }
}

/// The exact engine for three arguments, kept out of line.
#[cold]
#[inline(never)]
const fn hypot3_accurate(x: f64, y: f64, z: f64) -> f64 {
    hypot_engine(&[x, y, z])
}

// ===========================================================================
// Public functions
// ===========================================================================

/// The three-dimensional Euclidean norm √(x² + y² + z²), correctly rounded,
/// never negative.
///
/// The rules extend `hypot`'s: any infinite argument gives +∞, even when
/// another is NaN; otherwise any NaN gives the canonical NaN; all zeros give
/// +0; and a finite result is the exact root rounded once, to nearest with
/// ties to even, overflowing to +∞ and possibly subnormal. The result does
/// not depend on the order or the signs of the arguments, and
/// `hypot3(x, y, z)` equals `hypotn(&[x, y, z])` bit for bit, as
/// `hypot3(x, y, 0)` equals `hypot(x, y)`.
///
/// Like [`hypot`], `hypot3` first tries the fast route, which the exact
/// engine's uniqueness makes bit-identical: the three-square estimate of
/// `hypot3_fast` when all three magnitudes take part, [`hypot`]'s own
/// dispatch when the smallest is zero, and the two-term route with
/// claim 8's tie handling when the smallest is so far below the largest
/// that its square sits under the residual lattice. The exact engine stays
/// as the accurate path, for tiny inputs and for anything the fast routes
/// don't confirm.
#[must_use]
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "x, y and z are the function's mathematical argument names"
)]
pub const fn hypot3(x: f64, y: f64, z: f64) -> f64 {
    let (xm, ym, zm) = (
        x.to_bits() & !SIGN_MASK,
        y.to_bits() & !SIGN_MASK,
        z.to_bits() & !SIGN_MASK,
    );
    if xm >= EXP_MASK || ym >= EXP_MASK || zm >= EXP_MASK {
        return hypot3_accurate(x, y, z); // an infinity or a NaN: the engine's rules
    }
    // Sort the three magnitudes: for finite doubles the bit patterns order
    // like the values.
    let (mut ab, mut bb, mut cb) = (xm, ym, zm);
    if bb > ab {
        let t = ab;
        ab = bb;
        bb = t;
    }
    if cb > ab {
        let t = ab;
        ab = cb;
        cb = t;
    }
    if cb > bb {
        let t = bb;
        bb = cb;
        cb = t;
    }
    if ab < FAST_MIN_BITS {
        return hypot3_accurate(x, y, z); // a < 2^-960, zeros included
    }
    #[allow(clippy::cast_possible_wrap)] // the field is 63..=2046
    let k = (ab >> 52) as i64 - 1023;
    // b and c both below 2^(k - 60): the result is a (claim 1 at
    // hypot3_fast). k - 60 + 1023 is at least 3, so the bound is a normal
    // power of two.
    #[allow(clippy::cast_sign_loss)]
    if bb < ((k - EARLY_GAP + 1023) as u64) << 52 {
        return f64::from_bits(ab);
    }
    if cb == 0 {
        // A zero contributes nothing: hypot's dispatch decides.
        return hypot(f64::from_bits(ab), f64::from_bits(bb));
    }
    let k1 = k / 2;
    let (s1, s2) = (pow2(-k1), pow2(-(k - k1)));
    // The scaled smallest magnitude. The product can be inexact only when
    // an intermediate is subnormal, which puts zs far below TIE_MIN, where
    // both readings take the same branch (claim 8 at hypot_fast).
    let zs = f64::from_bits(cb) * s1 * s2;
    let r = if zs < TIE_MIN {
        hypot_fast_counted::<true>(ab, bb, k).0
    } else {
        hypot3_fast(ab, bb, cb, k)
    };
    match r {
        Some(v) => v,
        None => hypot3_accurate(x, y, z),
    }
}

/// The Euclidean norm of a slice, √(Σxᵢ²), correctly rounded, never
/// negative, for any length.
///
/// Every square is accumulated exactly (no term is ever lost, however
/// small), and the root is rounded once, to nearest with ties to even. Any
/// infinite element gives +∞, even when another element is NaN and
/// wherever it sits in the slice; otherwise any NaN gives the canonical
/// NaN. An empty slice or a slice of zeros gives +0, and a single element
/// gives its absolute value exactly. The result does not depend on the
/// order or the signs of the elements, and it agrees bit for bit with
/// `hypot` and `hypot3` on two and three elements.
///
/// Slices of two and three elements go through [`hypot`] and [`hypot3`],
/// whose fast routes return the engine's exact bits; longer slices first
/// try a double-double sum of squares and root, whose result is returned
/// only when a rigorous rounding test proves it is the correctly rounded
/// one, and otherwise run the exact engine. A slice of one gives |x| with the
/// engine's special-value rules, decided from bits alone.
#[must_use]
pub const fn hypotn(xs: &[f64]) -> f64 {
    match xs.len() {
        0 => 0.0,
        1 => {
            let m = xs[0].to_bits() & !SIGN_MASK;
            if m > EXP_MASK {
                f64::from_bits(CANONICAL_NAN) // NaN, canonical as the engine
            } else {
                f64::from_bits(m) // |x| exactly, infinity included
            }
        }
        2 => hypot(xs[0], xs[1]),
        3 => hypot3(xs[0], xs[1], xs[2]),
        _ => match hypotn_fast(xs) {
            Some(r) => r,
            None => hypot_engine(xs),
        },
    }
}

// ===========================================================================
// hypotn's fast route: a double-double sum of squares, a double-double root,
// and Ziv's rounding test
// ===========================================================================

/// An element more than this many binades below the largest is left out of
/// the fast route's sum; [`hypotn_fast`]'s claim 3 bounds what that costs.
const DROP_GAP: i64 = 400;

/// The fast route serves slices up to this length, so that the scaled sum
/// stays inside the double-double root's range (claim 4). It is a `u64`, and
/// lengths are widened to `u64` to meet it, so the same test is written for
/// every target: on a 32-bit target no slice can reach it.
const MAX_FAST_LEN: u64 = 1 << 50;

/// u², exactly: 2⁻¹⁰⁶.
const U2: f64 = U * U;

/// The ε of the rounding test for a slice of `n` elements (claim 5), formed
/// with every rounding covered by its constants' slack.
#[inline]
const fn hypotn_fast_eps(n: u64) -> f64 {
    #[allow(clippy::cast_precision_loss, reason = "n < 2^50: exact")]
    let nf = n as f64;
    nf * (3.0 * U2) + 65.0 * U2
}

/// The relative error bound on the double-double sum of squares, before
/// the root (claim 3), for the self-check that measures it.
#[cfg(test)]
const fn hypotn_fast_sum_bound(n: u64) -> f64 {
    #[allow(clippy::cast_precision_loss, reason = "n < 2^50: exact")]
    let nf = n as f64;
    nf * (4.0 * U2 * (1.0 + 1.0 / 1_099_511_627_776.0) + 2.0 * pow2(-801))
}

/// The bits of 2^(k − `DROP_GAP`), or of the largest double below every
/// nonzero magnitude when that power is below 2⁻¹⁰⁷⁴: an element is kept
/// when its magnitude's bits are at least these.
#[inline]
const fn drop_floor(k: i64) -> u64 {
    let e = k - DROP_GAP;
    #[allow(clippy::cast_sign_loss, reason = "each shift is checked nonnegative")]
    if e >= -1022 {
        ((e + 1023) as u64) << 52
    } else if e >= -1074 {
        1 << (e + 1074) as u64
    } else {
        0
    }
}

/// The double-double sum of the kept elements' squares, each scaled by
/// 2^(−k), for a finite slice whose largest magnitude is in [2^k, 2^(k+1))
/// with k ≥ −960 (claims 2 and 3 at [`hypotn_fast`]).
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "k, i, m, x, p, e: the exponent, the index, the magnitude, the scaled element and its exact square"
)]
const fn scaled_sum(xs: &[f64], k: i64) -> Dd {
    let scale = inv_pow2(k);
    let floor = drop_floor(k);
    let mut acc = Dd { hi: 0.0, lo: 0.0 };
    let mut i = 0;
    while i < xs.len() {
        let m = xs[i].to_bits() & !SIGN_MASK;
        if m >= floor && m != 0 {
            let x = f64::from_bits(m) * scale; // exact (claim 2)
            let (p, e) = two_product(x, x);
            acc = acc.add(Dd { hi: p, lo: e });
        }
        i += 1;
    }
    acc
}

/// The correctly rounded √(Σxᵢ²) of a slice of four or more elements, or
/// `None` when the route doesn't apply or its rounding test can't decide;
/// the caller then runs the exact engine, which returns the same bits
/// wherever both apply (the correctly rounded result is unique).
///
/// # The argument
///
/// Write u = 2⁻⁵³, n for the slice's length, and a for its largest
/// magnitude, in [2^k, 2^(k+1)).
///
/// 1. **Where it applies.** Every element is finite (an infinity or a NaN
///    goes to the engine, which applies the special-value rules), n is at
///    most 2⁵⁰, and a ≥ 2⁻⁹⁶⁰ (so k ≥ −960; smaller slices, zeros
///    included, go to the engine).
/// 2. **The scaling and the squares are exact.** Each kept element x
///    (|x| ≥ 2^(k − 400)) is scaled by 2^(−k) ([`inv_pow2`]): the product
///    lies in [2⁻⁴⁰⁰, 2), normal, so it is exact. Its square is formed
///    exactly by `two_product` (the operand is below 2⁹⁹⁵ and the square at
///    least 2⁻⁸⁰⁰, above 2⁻⁹⁶⁹), as a normalized pair (p, e), |e| ≤ ½ulp(p).
///    Write S for the sum of all the scaled squares; S ≥ 1, since a's
///    scaled square is.
/// 3. **The sum is within n·(4u²·(1 + 2⁻⁴⁰) + 2⁻⁸⁰⁰) of S, relative.**
///    Each double-double addition of a square errs by at most
///    4u²·(|acc| + |square|) (`Dd::add`), and both are positive and at most
///    the partial sum, itself at most S·(1 + 2⁻⁹⁰), so each addition errs by
///    at most 4u²·(1 + 2⁻⁹⁰)·S and at most n of them run. Each left-out
///    element has a scaled square below 2⁻⁸⁰⁰, so together they are below
///    n·2⁻⁸⁰⁰ ≤ n·2⁻⁸⁰⁰·S.
/// 4. **The root is within 64u² of the root of the computed sum.** The
///    computed sum Ŝ has a head of at least 1 (the largest square alone is,
///    and every term is positive) and below 4n·(1 + 2⁻⁹⁰) ≤ 2⁵³, inside
///    `Dd::square_root`'s range [1, 2⁵⁷], whose stated bound is 64u².
///    With Ŝ = S·(1 + δ), √Ŝ = √S·(1 + δ)^(1/2) and |(1 + δ)^(1/2) − 1| ≤
///    |δ|/2·(1 + |δ|), so the root is within
///    n·(2u² + 2⁻⁸⁰¹)·(1 + 2⁻³⁹) + 64u²·(1 + 2⁻⁴⁰) of √S, relative.
/// 5. **The rounding test's ε covers it.** ε = fl(fl(n·3u²) + 65u²): n is
///    exact as a double, 3u² and 65u² are exact, and the two roundings lower
///    the sum by at most a factor (1 − u)², while 3u²·(1 − u)² exceeds
///    (2u² + 2⁻⁸⁰¹)·(1 + 2⁻³⁹) and 65u²·(1 − u)² exceeds 64u²·(1 + 2⁻⁴⁰).
///    So Ziv's test (`round_dd`) returns a result only when it is the
///    correctly rounded √S, and an exact tie, which no interval around it
///    can avoid straddling, always goes to the engine.
/// 6. **The final scaling overflows exactly when the true result does.**
///    The rounded root r is in [1, 2√n), and r·2^k with k ≤ 1023 is exact
///    unless r ≥ 2 at k = 1023, where it becomes +∞, exactly when the true
///    result reaches IEEE 754-2019's overflow threshold (§4.3.1, p. 27), as
///    claim 6 at `hypot`'s fast route argues. k ≥ −960 keeps every result
///    normal.
#[inline]
const fn hypotn_fast(xs: &[f64]) -> Option<f64> {
    let n = xs.len();
    if n as u64 > MAX_FAST_LEN {
        return None;
    }
    let mut top = 0_u64;
    let mut i = 0;
    while i < n {
        let m = xs[i].to_bits() & !SIGN_MASK;
        if m >= EXP_MASK {
            return None; // an infinity or a NaN: the engine's rules
        }
        if m > top {
            top = m;
        }
        i += 1;
    }
    if top < FAST_MIN_BITS {
        return None; // the largest magnitude is below 2^-960, zeros included
    }
    #[allow(clippy::cast_possible_wrap, reason = "the field is 63..=2046")]
    let k = (top >> 52) as i64 - 1023;
    let acc = scaled_sum(xs, k);
    match round_dd(acc.square_root(), hypotn_fast_eps(n as u64)) {
        Some(r) => Some(r * pow2(k)),
        None => None,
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
    use super::super::hypot::{EARLY_GAP, FAST_MIN_BITS, U, pow2};
    use super::{STEPS3, Squares3, TIE_MIN, exact_sign3, hypot3_accurate, hypot3_fast_counted};
    use super::{U2, hypotn_fast, hypotn_fast_eps, hypotn_fast_sum_bound, scaled_sum};
    use super::{estimate3, hypot3, hypotn, residual3, sign_of_sum3};
    use crate::algebraic::hypot::hypot_engine;
    use crate::arith::eft::{two_product, two_sum};
    use crate::primitives::exact::Exact;
    use crate::primitives::repr::{EXP_MASK, FRAC_MASK};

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

    /// Pythagorean quadruples (m² + n² − p², 2mp, 2np, m² + n² + p²) with
    /// the diagonal d odd in [2⁵³, 2⁵⁴) and the odd leg at most 2⁵³: every
    /// leg is then an exact double and the sum of squares is exactly d², a
    /// midpoint. d ≡ 1 (mod 4) ties down and d ≡ 3 (mod 4) ties up.
    fn quadruple(next: &mut impl FnMut() -> u64) -> Option<(f64, f64, f64, u64)> {
        let m = (1_u64 << 26) + next() % ((1 << 26) * 4 / 10);
        let n = 1 + next() % m;
        let p = 1 + next() % m;
        let d = m * m + n * n + p * p;
        let a1 = (m * m + n * n).checked_sub(p * p)?;
        if a1 == 0 || d.is_multiple_of(2) || !(1 << 53..1 << 54).contains(&d) || a1 > 1 << 53 {
            return None;
        }
        debug_assert_eq!(
            u128::from(a1) * u128::from(a1)
                + u128::from(2 * m * p) * u128::from(2 * m * p)
                + u128::from(2 * n * p) * u128::from(2 * n * p),
            u128::from(d) * u128::from(d)
        );
        #[allow(
            clippy::cast_precision_loss,
            reason = "the odd leg is at most 2^53 and the even legs are even below 2^54"
        )]
        Some((a1 as f64, (2 * m * p) as f64, (2 * n * p) as f64, d))
    }

    /// The three-square fast path on sorted finite magnitudes, if `hypot3`
    /// would send them there: the result and its step count.
    fn fast3(x: f64, y: f64, z: f64) -> Option<(Option<f64>, u32)> {
        let (mut ab, mut bb, mut cb) = (x.to_bits(), y.to_bits(), z.to_bits());
        if bb > ab {
            core::mem::swap(&mut ab, &mut bb);
        }
        if cb > ab {
            core::mem::swap(&mut ab, &mut cb);
        }
        if cb > bb {
            core::mem::swap(&mut bb, &mut cb);
        }
        if ab < FAST_MIN_BITS || cb == 0 {
            return None;
        }
        let k = i64::try_from(ab >> 52).expect("field") - 1023;
        let gap = u64::try_from(k - EARLY_GAP + 1023).expect("bound");
        if bb < gap << 52 {
            return None;
        }
        let k1 = k / 2;
        let zs = f64::from_bits(cb) * pow2(-k1) * pow2(-(k - k1));
        if zs < TIE_MIN {
            return None;
        }
        Some(hypot3_fast_counted(ab, bb, cb, k))
    }

    /// Claim 3 of the three-square route in practice: the estimate is
    /// confirmed within the allowed steps on random triples, close triples,
    /// quadruple ties and their neighbors, and the result always equals the
    /// exact engine's. (A run on this seed counted 239,038 inputs confirmed
    /// with no step, 4,811 with one, and none with two or more.)
    #[test]
    fn hypot3_fast_estimate_is_confirmed_within_its_steps() {
        let mut next = draws(0x4859_3001);
        let mut most = 0;
        let mut counts = [0_u32; 6];
        let mut checked = 0;
        for i in 0..400_000_u32 {
            let (x, y, z) = match i % 4 {
                0 => {
                    // Random magnitudes with exponents at most 60 apart.
                    let xb = 0x0400_0000_0000_0000 + next() % 0x7800_0000_0000_0000;
                    let yb = xb - (next() % (60 << 52)).min(xb - 1);
                    let zb = xb - (next() % (60 << 52)).min(xb - 1);
                    (f64::from_bits(xb), f64::from_bits(yb), f64::from_bits(zb))
                }
                1 => {
                    let x = f64::from_bits((next() & FRAC_MASK) | 0x3FF0_0000_0000_0000);
                    #[allow(clippy::cast_precision_loss, reason = "20-bit draws")]
                    let y = x * (1.0 - (next() >> 44) as f64 * U);
                    #[allow(clippy::cast_precision_loss, reason = "20-bit draws")]
                    let z = x * (1.0 - (next() >> 44) as f64 * U);
                    (x, y, z)
                }
                2 => match quadruple(&mut next) {
                    Some((x, y, z, _)) => (x, y, z),
                    None => continue,
                },
                _ => match quadruple(&mut next) {
                    Some((x, y, z, _)) => (x, y, f64::from_bits(z.to_bits() + 1)),
                    None => continue,
                },
            };
            if let Some((r, steps)) = fast3(x, y, z) {
                checked += 1;
                let want = hypot3_accurate(x, y, z);
                assert_eq!(
                    r.map(f64::to_bits),
                    Some(want.to_bits()),
                    "hypot3({x:e}, {y:e}, {z:e})"
                );
                most = most.max(steps);
                counts[steps as usize] += 1;
            }
        }
        assert!(checked > 200_000, "too few fast-path inputs: {checked}");
        assert!(most <= STEPS3, "{most} steps used");
        assert_eq!(counts[5], 0, "the estimate fell back to the exact engine");
    }

    /// Claim 4 of the three-square route: on near-midpoint sums the filter
    /// never decides a sign the exact accumulator contradicts, and it
    /// decides most inputs. The terms are built as `position3` builds them,
    /// around the estimate at quadruple ties and random triples.
    #[test]
    fn hypot3_filter_never_decides_the_wrong_sign() {
        let mut next = draws(0x4859_3002);
        let mut decided = 0;
        let mut cases = 0;
        while cases < 1_000_000 {
            let (x, y, z) = if cases % 2 == 0 {
                match quadruple(&mut next) {
                    Some((x, y, z, _)) => {
                        let jiggle = next() % 3;
                        (x, y, f64::from_bits(z.to_bits() + jiggle - 1))
                    }
                    None => continue,
                }
            } else {
                (
                    f64::from_bits((next() & FRAC_MASK) | 0x3FF0_0000_0000_0000),
                    f64::from_bits((next() & FRAC_MASK) | 0x3FE0_0000_0000_0000),
                    f64::from_bits((next() & FRAC_MASK) | 0x3FD0_0000_0000_0000),
                )
            };
            // Scale to [1, 2) as hypot3_fast does: the ties are integers.
            let k = i64::try_from(x.to_bits().max(y.to_bits()) >> 52).expect("field") - 1023;
            let s = pow2(-k);
            let (xs, ys, zs) = (x * s, y * s, z * s);
            let (x2h, x2l) = two_product(xs, xs);
            let (y2h, y2l) = two_product(ys, ys);
            let (z2h, z2l) = two_product(zs, zs);
            let (s1h, e1) = two_sum(x2h, y2h);
            let (s_hi, e2) = two_sum(s1h, z2h);
            let q = Squares3 {
                s_hi,
                lows: [e1, e2, x2l, y2l, z2l],
            };
            let r0 = estimate3(&q);
            for r in [
                f64::from_bits(r0.to_bits() - 1),
                r0,
                f64::from_bits(r0.to_bits() + 1),
            ] {
                let (t, base, mag) = residual3(r, &q);
                let ulp = f64::from_bits(r.to_bits() & EXP_MASK) * (2.0 * U);
                let h = 0.5 * ulp;
                for (u, v) in [(-(r * ulp), -(h * h)), (r * (2.0 * h), -(h * h))] {
                    let terms = [t[0], t[1], t[2], t[3], t[4], t[5], t[6], u, v];
                    let got = sign_of_sum3(base, mag, &terms);
                    let exact = exact_sign3(&terms);
                    assert_eq!(got, exact, "sign at r = {r:e} for ({x:e}, {y:e}, {z:e})");
                    let sum = base + u + v;
                    let mag2 = mag + u.abs() + v.abs();
                    if sum.abs() > super::FILTER_C3 * U * mag2 {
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

    /// `position3` halves the midpoint gap below a power of two. Each pair
    /// here comes from the two-term half-gap table: `x` sits just below 2
    /// and `y` is sized so that the root of `x² + y²` lies strictly between
    /// `2 − 2⁻⁵²` and `2 − 2⁻⁵³`, above the lower midpoint of the binade
    /// edge, where only the halved gap classifies 2 as one step too high.
    /// The third operand `2⁻¹⁰⁰` moves the root by under `2⁻²⁰⁰` and keeps
    /// every case inside that band (checked exactly when the table was
    /// built), so `position3` must step down from 2 and hold at the float
    /// just below it.
    #[test]
    fn hypot3_position_halves_the_gap_below_a_power_of_two() {
        let cases: [(u64, u64); 12] = [
            (0x3FFF_FFFF_FFFF_FFFF, 0x3E56_A09E_667F_3BCC),
            (0x3FFF_FFFF_FFFF_FFF8, 0x3E75_E8AD_D236_A58D),
            (0x3FFF_FFFF_FFFF_FFF0, 0x3E7F_7EFB_EB8D_4F0D),
            (0x3FFF_FFFF_FFFF_FFE8, 0x3E83_6406_3044_5301),
            (0x3FFF_FFFF_FFFF_FFE0, 0x3E86_732F_8D0E_2F71),
            (0x3FFF_FFFF_FFFF_FFD8, 0x3E89_23BD_7E25_1644),
            (0x3FFF_FFFF_FFFF_FFD0, 0x3E8B_916E_D689_64E1),
            (0x3FFF_FFFF_FFFF_FFC8, 0x3E8D_CCA0_D0CB_F3FA),
            (0x3FFF_FFFF_FFFF_FFC0, 0x3E8F_DFEF_EFEB_E3C5),
            (0x3FFF_FFFF_FFFF_FFB0, 0x3E91_D522_4AAE_2ED6),
            (0x3FFF_FFFF_FFFF_FFA0, 0x3E93_8B79_579D_3E9B),
            (0x3FFF_FFFF_FFFF_FF98, 0x3E94_58D4_5554_9C09),
        ];
        let zs = super::pow2(-100);
        for (x, y) in cases {
            let (xs, ys) = (f64::from_bits(x), f64::from_bits(y));
            let (x2h, x2l) = two_product(xs, xs);
            let (y2h, y2l) = two_product(ys, ys);
            let (z2h, z2l) = two_product(zs, zs);
            let (s1h, e1) = two_sum(x2h, y2h);
            let (s_hi, e2) = two_sum(s1h, z2h);
            let q = super::Squares3 {
                s_hi,
                lows: [e1, e2, x2l, y2l, z2l],
            };
            assert!(
                matches!(super::position3(2.0, &q), super::Step::Down),
                "{x:#x}"
            );
            let below = f64::from_bits(0x3FFF_FFFF_FFFF_FFFF);
            assert!(
                matches!(super::position3(below, &q), super::Step::Here),
                "{x:#x}"
            );
        }
    }

    /// Claim 8: a strictly positive third operand far below the other two
    /// turns every exact two-term tie into a round up, on both tie
    /// residues, through the public `hypot3`; just above the dispatch
    /// boundary the three-square route returns the same bits. The engine
    /// decides every expected value.
    #[test]
    fn hypot3_tiny_third_term_takes_ties_upward() {
        let mut next = draws(0x4859_3003);
        let mut residues = [0_u32; 2];
        let mut found = 0_u32;
        while found < 4_000 {
            // A two-term tie with the odd leg exact: w odd in [2^53, 2^54)
            // and legs 2mn and (m - n)(m + n), with n >= m/2 so the odd leg
            // stays well under 2^53. m^2 + n^2 is 1 (mod 4), so every other
            // case scales a smaller tie by 3 to reach the residue 3, where
            // a tie to even would also round up; the legs stay exact.
            let scale = if found & 1 == 0 { 1 } else { 3 };
            // The diagonal grows like scale * 2 * m^2, so m is drawn near
            // 2^26.5 / sqrt(2 * scale): 76/64 of 2^26 unscaled, 44/64 scaled.
            let base = if scale == 1 { 76_u64 << 20 } else { 44 << 20 };
            let m = base + next() % (base / 4);
            let n = m / 2 + next() % (m - m / 2);
            let w = scale * (m * m + n * n);
            let leg = scale * (m * m - n * n);
            if w & 1 == 0 || !(1 << 53..1 << 54).contains(&w) || leg == 0 || leg > 1 << 53 {
                continue;
            }
            found += 1;
            #[allow(clippy::cast_precision_loss, reason = "exact by the bounds above")]
            let (x, y) = ((scale * 2 * m * n) as f64, leg as f64);
            #[allow(clippy::cast_precision_loss, reason = "w + 1 is even below 2^54")]
            let above = (w + 1) as f64;
            residues[usize::try_from((w >> 1) & 1).expect("bit")] += 1;
            for tb in [
                1_u64,                   // the smallest subnormal
                (1023 - 400) << 52,      // zs far below TIE_MIN
                (1023 + 53 - 451) << 52, // zs just below TIE_MIN
                (1023 + 53 - 450) << 52, // zs at TIE_MIN: the other route
                (1023 + 53 - 449) << 52, // zs just above TIE_MIN
            ] {
                let t = f64::from_bits(tb);
                let got = hypot3(x, y, t);
                assert_eq!(
                    got.to_bits(),
                    above.to_bits(),
                    "hypot3({m}, {n}, {tb:#x}) missed the round up"
                );
                assert_eq!(
                    got.to_bits(),
                    hypot3_accurate(x, y, t).to_bits(),
                    "hypot3({m}, {n}, {tb:#x}) against the engine"
                );
            }
        }
        assert!(
            residues[0] > 500 && residues[1] > 500,
            "one tie residue missing: {residues:?}"
        );
    }

    /// The public dispatch agrees with the exact engine across its seams:
    /// the early-return gap, the tie-route boundary, a zero smallest
    /// operand, signs and orders, and magnitudes crossing 2^-960.
    #[test]
    fn hypot3_dispatch_agrees_with_the_engine() {
        let mut next = draws(0x4859_3004);
        for _ in 0..120_000 {
            let xb = 0x0010_0000_0000_0000 + next() % 0x7FE0_0000_0000_0000;
            let gap_b = next() % 70;
            let gap_c = next() % 520;
            let yb = (xb - (gap_b << 52).min(xb - 1)) ^ (next() & 0xFFF);
            let zb = match next() % 8 {
                0 => 0,
                1 => 1 + next() % 4, // deep subnormals
                _ => (xb - (gap_c << 52).min(xb - 1)) ^ (next() & 0xFFF),
            };
            let sx = next() & (1 << 63);
            let sy = next() & (1 << 63);
            let sz = next() & (1 << 63);
            let (x, y, z) = (
                f64::from_bits(xb | sx),
                f64::from_bits(yb | sy),
                f64::from_bits(zb | sz),
            );
            let got = hypot3(x, y, z).to_bits();
            let want = hypot3_accurate(x, y, z).to_bits();
            assert_eq!(got, want, "hypot3({x:e}, {y:e}, {z:e})");
        }
    }

    /// `hypotn`'s length dispatch returns the engine's bits for every
    /// length it special-cases, specials included.
    #[test]
    fn hypotn_dispatch_matches_the_engine_per_length() {
        let mut next = draws(0x4859_3005);
        let specials = [
            0x7FF0_0000_0000_0000_u64, // +inf
            0xFFF0_0000_0000_0000,     // -inf
            0x7FF8_0000_0000_BEEF,     // NaN with a payload
            0,
            0x8000_0000_0000_0000, // -0
            1,                     // the smallest subnormal
            0x7FEF_FFFF_FFFF_FFFF, // the largest double
        ];
        let mut buf = [0.0_f64; 5];
        for case in 0..60_000_u32 {
            let len = usize::try_from(case % 6).expect("length").min(5);
            for slot in buf.iter_mut().take(len) {
                let bits = if next().is_multiple_of(5) {
                    specials[usize::try_from(next()).expect("index") % specials.len()]
                } else {
                    next()
                };
                *slot = f64::from_bits(bits);
            }
            let xs = &buf[..len];
            assert_eq!(
                hypotn(xs).to_bits(),
                super::hypot_engine(xs).to_bits(),
                "hypotn at length {len}"
            );
        }
    }

    /// A seeded vector of one of the fast route's input shapes.
    fn shaped_vector(next: &mut impl FnMut() -> u64, shape: u64, len: usize) -> [f64; 64] {
        let frac = |u: u64| u & FRAC_MASK;
        let mut out = [0.0; 64];
        for (i, slot) in out.iter_mut().enumerate().take(len) {
            *slot = {
                let u = next();
                let sign = u & 1 << 63;
                let bits = match shape {
                    // parcel-scale: magnitudes up to about 1000
                    0 => (1013 + (u >> 52) % 10) << 52 | frac(u),
                    // a wide exponent spread
                    1 => (523 + (u >> 52) % 1000) << 52 | frac(u),
                    // one dominant element, the rest about 2^-450 of it
                    2 if i == 0 => 1023 << 52 | frac(u),
                    2 => (573 + (u >> 52) % 4) << 52 | frac(u),
                    // zeros mixed in
                    3 if u.is_multiple_of(3) => 0,
                    3 => (1000 + (u >> 52) % 40) << 52 | frac(u),
                    // near the top of the range: k = 1023, overflow possible
                    4 => (2040 + (u >> 52) % 7) << 52 | frac(u),
                    // near the bottom: the largest just above 2^-960
                    5 => (63 + (u >> 52) % 3) << 52 | frac(u),
                    // subnormal elements under a normal largest one
                    6 if i == 0 => (70 + (u >> 52) % 3) << 52 | frac(u),
                    _ => frac(u) | 1,
                };
                f64::from_bits(sign | bits)
            };
        }
        out
    }

    /// The fast route agrees with the exact engine bit for bit on seeded
    /// vectors of lengths 4 to 64 in every shape, `hypotn` returns the
    /// engine's bits, and on parcel-scale vectors the route decides almost
    /// every input.
    #[test]
    fn hypotn_fast_route_agrees_with_the_engine() {
        let mut next = draws(0x4859_504E_0001);
        let (mut parcel_total, mut parcel_engine) = (0_u32, 0_u32);
        for shape in 0..7 {
            for len in 4..=64 {
                for _ in 0..40 {
                    let buf = shaped_vector(&mut next, shape, len);
                    let xs = &buf[..len];
                    let want = hypot_engine(xs).to_bits();
                    assert_eq!(hypotn(xs).to_bits(), want, "shape {shape} len {len}");
                    match hypotn_fast(xs) {
                        Some(r) => assert_eq!(r.to_bits(), want, "shape {shape} len {len}"),
                        None if shape == 0 => parcel_engine += 1,
                        None => {}
                    }
                    if shape == 0 {
                        parcel_total += 1;
                    }
                }
            }
        }
        assert!(
            parcel_engine * 100 <= parcel_total,
            "{parcel_engine} of {parcel_total}"
        );
    }

    /// Exact ties go to the engine: a Pythagorean quadruple with zeros
    /// appended lands exactly on a midpoint, which the route can't decide.
    #[test]
    fn hypotn_fast_route_leaves_ties_to_the_engine() {
        let mut next = draws(0x4859_504E_0002);
        let mut found = 0;
        while found < 200 {
            let Some((a, b, c, _)) = quadruple(&mut next) else {
                continue;
            };
            let xs = [a, b, c, 0.0, -0.0];
            assert!(hypotn_fast(&xs).is_none());
            assert_eq!(hypotn(&xs).to_bits(), hypot3(a, b, c).to_bits());
            found += 1;
        }
    }

    /// Claim 3, measured: the double-double sum is within its stated bound
    /// of the exact sum of squares, every left-out element included, on
    /// seeded vectors of lengths 4 to 64. Claim 5's ε covers claims 3 and 4.
    #[test]
    fn hypotn_fast_sum_meets_its_bound() {
        let mut next = draws(0x4859_504E_0003);
        for shape in [0_u64, 1, 2, 3] {
            for len in 4..=64 {
                for _ in 0..20 {
                    let buf = shaped_vector(&mut next, shape, len);
                    let xs = &buf[..len];
                    let top = xs
                        .iter()
                        .map(|x| x.to_bits() & !(1 << 63))
                        .max()
                        .expect("nonempty");
                    let k = i64::try_from(top >> 52).expect("field") - 1023;
                    let acc = scaled_sum(xs, k);
                    // exact S − Ŝ·4^k, every element included
                    let mut diff = Exact::zero();
                    for &x in xs {
                        diff.add_product(x, x, false);
                    }
                    diff.add_product(acc.hi, pow2(2 * k), true);
                    diff.add_product(acc.lo, pow2(2 * k), true);
                    if let Some(e) = diff.exponent() {
                        // |diff| < 2^(e + 1) must be within the bound of S >= 4^k
                        let limit = hypotn_fast_sum_bound(len as u64) * pow2(2 * k);
                        assert!(pow2(e + 1) <= limit, "shape {shape} len {len}");
                    }
                }
            }
        }
        for n in [4_u64, 64, 1 << 20, 1 << 50] {
            #[allow(clippy::cast_precision_loss, reason = "n <= 2^50: exact")]
            let need =
                hypotn_fast_sum_bound(n) / 2.0 * (1.0 + pow2(-39)) + 64.0 * U2 * (1.0 + pow2(-40));
            assert!(hypotn_fast_eps(n) >= need, "n = {n}");
        }
    }
}
