// src/primitives/rem.rs

//! Remainders: `fmod`, `remainder`, `remquo`, and `rem_euclid` built on
//! `fmod`.
//!
//! The first three are exact: the remainder of two doubles is always itself a
//! double, so no rounding ever happens. The engine is one integer long
//! division over the normalized significands, done in chunks of up to 64
//! bits through `u128`, with the quotient's low bits carried along for
//! `remquo`. `rem_euclid` adds |y| to a negative `fmod` result and rounds
//! that one sum once; its own documentation carries the argument.
//!
//! # The representability invariant
//!
//! Both operands are integer multiples of the subnormal quantum 2^−1074,
//! and so is every value these functions produce: the truncation remainder
//! R·2^scale, and the corrected remainder (My − R)·2^scale. Each result is
//! also smaller in magnitude than |y| ≤ MAX. A multiple of the quantum
//! below MAX is exactly a double — subnormal results included — which is
//! why `compose` may shift right past 2^−1074: every bit it shifts out is
//! provably zero.
//!
//! # Bounds
//!
//! After normalization the exponents lie in [−1126, 971], so the exponent
//! difference d is at most 2097 and the division loop runs at most
//! ⌈2097/64⌉ = 33 iterations: the worst-case running time is bounded for
//! every input. Inside the loop R < My < 2^53 and the chunk k ≤ 64, so the
//! shifted remainder is below 2^117 and fits `u128`; the chunk quotient is
//! below 2^65 and is accumulated in `u128` before reduction mod 2^32.

use crate::primitives::exact::{Exact, round_pack};
use crate::primitives::repr::{CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK, is_nan, normalize};

// ===========================================================================
// Shared engine
// ===========================================================================

/// What the shared prelude decided.
enum RemPrelude {
    /// Return this remainder (and quotient 0) unchanged.
    Done(f64),
    /// Both operands are finite and nonzero; proceed.
    Proceed,
}

/// The special-value ladder shared by all three functions, in the order of
/// the special-value table: NaN always wins, then the invalid cases, then
/// the pass-through cases. The returned quotient is always 0 on this path
/// (the x = ±0 and y = ±∞ cases have a true nearest quotient of 0, and a
/// NaN result stores 0 by project rule).
const fn rem_prelude(x: f64, y: f64) -> RemPrelude {
    let xb = x.to_bits();
    let yb = y.to_bits();
    if is_nan(xb) || is_nan(yb) {
        return RemPrelude::Done(f64::from_bits(CANONICAL_NAN));
    }
    let x_mag = xb & !SIGN_MASK;
    let y_mag = yb & !SIGN_MASK;
    if x_mag == EXP_MASK || y_mag == 0 {
        // x infinite or y zero: invalid, canonical NaN.
        return RemPrelude::Done(f64::from_bits(CANONICAL_NAN));
    }
    if x_mag == 0 || y_mag == EXP_MASK {
        // x = ±0 (y nonzero), or y infinite with x finite: x unchanged.
        return RemPrelude::Done(x);
    }
    RemPrelude::Proceed
}

/// The chunked long division: R = (Mx·2^d) mod My and the truncated
/// quotient mod 2^32, all exact by induction on the chunks.
///
/// Precondition: d ≥ 0 (|x|'s exponent is not below |y|'s).
const fn divide(mx: u64, my: u64, d: i64) -> (u64, u64) {
    let mut remainder = mx % my;
    let mut quotient = (mx / my) as u128; // 0 or 1: both are in [2^52, 2^53)
    let mut d = d;
    while d > 0 {
        let k = if d > 64 {
            64_u32
        } else {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 1 ≤ d ≤ 64
            {
                d as u32
            }
        };
        // R < 2^53 and k ≤ 64, so the shifted value is below 2^117.
        let t = (remainder as u128) << k;
        let my128 = my as u128;
        // The chunk quotient is below 2^65; accumulate in u128, keep 32 bits.
        quotient = ((quotient << k) + t / my128) & 0xFFFF_FFFF;
        #[allow(clippy::cast_possible_truncation)] // t % my < my < 2^53
        {
            remainder = (t % my128) as u64;
        }
        d -= k as i64;
    }
    #[allow(clippy::cast_possible_truncation)] // quotient was masked to 32 bits
    (remainder, quotient as u64)
}

/// Composes sign · r · 2^scale exactly, r < 2^53.
///
/// The value is renormalized first; if it lands below the subnormal
/// quantum, the representability invariant (module docs) guarantees the
/// shifted-out bits are zero, so the shift loses nothing.
const fn compose(sign: u64, r: u64, scale: i64) -> f64 {
    if r == 0 {
        return f64::from_bits(sign); // a zero result keeps the given sign
    }
    // r < 2^53 gives leading_zeros ≥ 11, so this shift never underflows;
    // afterward value = m·2^e with 2^52 ≤ m < 2^53.
    let shift_up = r.leading_zeros() - 11;
    let m = r << shift_up;
    let e = scale - shift_up as i64;
    if e >= -1074 {
        #[allow(clippy::cast_sign_loss)] // e + 1075 ≥ 1
        return f64::from_bits(sign | (((e + 1075) as u64) << 52) | (m & FRAC_MASK));
    }
    // Subnormal: the invariant makes the shifted-out bits zero.
    let down = -1074 - e;
    if down >= 53 {
        // Unreachable under the representability invariant (a nonzero
        // multiple of the quantum cannot lie below it); kept so the shift
        // width below is provably in range on every path.
        return f64::from_bits(sign);
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 1 ≤ down ≤ 52
    f64::from_bits(sign | (m >> down as u32))
}

// ===========================================================================
// fmod
// ===========================================================================

/// The remainder of the truncated division: x − trunc(x/y)·y, exact.
///
/// This is C23 `fmod` (N3220 §7.12.10.1, pp. 265–266; Annex F.10.7.1,
/// pp. 533–534); it is not an IEEE 754 operation. The result has x's sign,
/// zero results included (§7.12.10.1), and |result| < |y|.
///
/// # Exactness
///
/// |x| = n·|y| + R·2^ey with R from the chunked long division, every step
/// of which is integer arithmetic (module docs give the bounds and the
/// representability argument). When |x| < |y| the quotient is 0 and x is
/// returned unchanged.
///
/// # Special values
///
/// NaN operands, infinite x and zero y give the canonical NaN; `fmod(±0, y)
/// = ±0` for nonzero y; `fmod(x, ±∞) = x` for finite x.
#[must_use]
pub const fn fmod(x: f64, y: f64) -> f64 {
    if let RemPrelude::Done(r) = rem_prelude(x, y) {
        return r;
    }
    let xb = x.to_bits();
    let (mx, ex) = normalize(xb);
    let (my, ey) = normalize(y.to_bits());
    if ex < ey {
        return x; // |x| < |y|: Mx < 2^53 ≤ 2·My and 2^ex ≤ 2^(ey−1)
    }
    let (r, _) = divide(mx, my, ex - ey);
    compose(xb & SIGN_MASK, r, ey)
}

// ===========================================================================
// remainder / remquo
// ===========================================================================

/// The IEEE remainder together with the low quotient bits; the engine
/// behind [`remainder`] and [`remquo`].
///
/// Returns the remainder and n mod 2^32, where n is the integer nearest
/// x/y (ties to even).
const fn remainder_core(x: f64, y: f64) -> (f64, u64) {
    let xb = x.to_bits();
    let yb = y.to_bits();
    let sign = xb & SIGN_MASK;
    let (mx, ex) = normalize(xb);
    let (my, ey) = normalize(yb);

    if ex < ey {
        // ey − ex ≥ 2 makes |x| < |y|/2 outright: |x| < 2^(ex+53) ≤
        // 2^(ey+51) ≤ |y|/2. At ey − ex = 1 the halves interleave and the
        // significands decide (§4.3 of the governing argument):
        if ey - ex == 1 && mx > my {
            // |y|/2 < |x| < |y|: the nearest multiple is ±y itself, so the
            // remainder is ±(2My − Mx)·2^ex with the sign flipped, n = 1.
            return (compose(sign ^ SIGN_MASK, 2 * my - mx, ex), 1);
        }
        // Otherwise the nearest multiple is 0 (the Mx = My tie has n ∈
        // {0, 1} equally near; 0 is even): x is its own remainder.
        return (x, 0);
    }

    let (r, q) = divide(mx, my, ex - ey);
    // The nearest-integer correction: with 0 ≤ R < My at scale 2^ey, the
    // quotient rounds up when 2R > My, and on the tie 2R = My when the
    // truncated quotient is odd (ties to even). 2R < 2^54: no overflow.
    if 2 * r > my || (2 * r == my && q & 1 == 1) {
        (
            (compose(sign ^ SIGN_MASK, my - r, ey)),
            (q + 1) & 0xFFFF_FFFF,
        )
    } else {
        (compose(sign, r, ey), q)
    }
}

/// The IEEE remainder: x − n·y with n the integer nearest x/y, ties to
/// even. Exact.
///
/// This is IEEE 754-2019 `remainder` (§5.3.1, p. 31: "always exact"); the
/// C23 name is `remainder` (N3220 §7.12.10.2, p. 266, whose footnote 279
/// quotes the same definition; Annex F.10.7.2, p. 534). |result| ≤ |y|/2,
/// and a zero result takes x's sign (§5.3.1).
///
/// # Special values
///
/// NaN operands, infinite x and zero y give the canonical NaN (invalid per
/// IEEE §7.2); `remainder(±0, y) = ±0` for nonzero y; `remainder(x, ±∞) =
/// x` for finite x.
#[must_use]
pub const fn remainder(x: f64, y: f64) -> f64 {
    if let RemPrelude::Done(r) = rem_prelude(x, y) {
        return r;
    }
    remainder_core(x, y).0
}

/// The IEEE remainder together with the low bits of the quotient, exact.
///
/// The remainder is bit-identical to [`remainder`]'s. The stored integer is
/// the low 31 bits of |n| — n being the integer nearest x/y, ties to even,
/// the same n the remainder is built from — negated when x and y have
/// opposite signs, and 0 whenever those 31 bits are zero (C requires the
/// sign only for a nonzero stored value). C23 `remquo` (N3220 §7.12.10.3,
/// p. 266; Annex F.10.7.3, p. 534) requires at least 3 quotient bits; 31
/// are provided.
///
/// # Special values
///
/// The remainder's special values are [`remainder`]'s. The stored quotient
/// is 0 when the remainder is NaN (a project rule: C leaves it unspecified,
/// and 0 matches `frexp`'s choice for its unspecified case), and 0 for
/// `remquo(±0, y)` and `remquo(x, ±∞)`, where the nearest quotient really
/// is 0.
#[must_use]
pub const fn remquo(x: f64, y: f64) -> (f64, i32) {
    if let RemPrelude::Done(r) = rem_prelude(x, y) {
        return (r, 0);
    }
    let (r, q) = remainder_core(x, y);
    let low31 = q & 0x7FFF_FFFF;
    #[allow(clippy::cast_possible_truncation)] // low31 < 2^31 fits i32
    let quotient = if low31 == 0 {
        0
    } else if (x.to_bits() ^ y.to_bits()) & SIGN_MASK != 0 {
        -(low31 as i32)
    } else {
        low31 as i32
    };
    (r, quotient)
}

// ===========================================================================
// rem_euclid
// ===========================================================================

/// Places the finite value with these bits in the accumulator, exactly,
/// with its sign (the raw significand at its raw exponent; see `fdim`).
const fn place_signed(acc: &mut Exact, bits: u64) {
    let field = (bits & EXP_MASK) >> 52;
    let frac = bits & FRAC_MASK;
    let (sig, raw_exp) = if field == 0 {
        (frac, -1074_i64)
    } else {
        #[allow(clippy::cast_possible_wrap)] // field <= 2046
        (frac | 1 << 52, field as i64 - 1075)
    };
    #[allow(
        clippy::cast_sign_loss,
        clippy::cast_possible_truncation,
        clippy::cast_lossless
    )]
    // 1074..=3119: always nonnegative.
    acc.add(bits & SIGN_MASK != 0, sig as u128, (raw_exp + 2148) as u32);
}

/// The Euclidean remainder of x by y: the value in [0, |y|) congruent to x
/// modulo |y|, correctly rounded.
///
/// It is `std`'s `f64::rem_euclid` formula, computed exactly:
/// r = `fmod(x, y)` (exact, with x's sign); a NaN r — a NaN input, an
/// infinite x or a zero y — gives the canonical NaN; a negative r becomes
/// r + |y|, formed exactly in the accumulator and rounded once; any other r
/// is returned as it is.
///
/// - **Correct rounding.** With `r_e` = x − |y|·⌊x/|y|⌋ in [0, |y|), a
///   nonnegative truncated remainder `r_t` already equals `r_e` exactly. A
///   negative one gives `r_e` = `r_t` + |y| exactly, and that sum is rounded
///   once, with ties to even through the exact sticky flag.
/// - **It can round up to |y|** when −`r_t` is below half an ulp of |y|, or
///   exactly half with |y|'s significand even: `rem_euclid(−2^−54, 1)` is 1.
/// - **No overflow:** 0 < `r_t` + |y| < |y| <= `MAX`, so the result is at
///   most |y|.
/// - **Bits match `std`'s for every non-NaN result,** because `std` forms
///   r + |y| with one IEEE addition, which rounds the same exact sum once
///   to nearest even.
/// - **Signs:** a nonnegative r is returned unchanged, so
///   `rem_euclid(−0, y)` is −0, as in `std`; every adjusted result is
///   positive.
/// - **Infinite y:** `fmod(x, ±∞)` is x for finite x, so the result is x
///   for x >= 0 and +∞ for negative finite x (−|x| + ∞), exactly what
///   `std` returns.
///
/// The `fmod` part follows N3220 §7.12.10.1 (pp. 265–266) and F.10.7.1;
/// the adjustment is the library's own rule.
#[must_use]
pub const fn rem_euclid(x: f64, y: f64) -> f64 {
    let r = fmod(x, y);
    let rb = r.to_bits();
    if is_nan(rb) {
        return f64::from_bits(CANONICAL_NAN);
    }
    // Strictly negative: -0 has the sign bit but is not below zero.
    if rb & SIGN_MASK != 0 && rb & !SIGN_MASK != 0 {
        let yb = y.to_bits() & !SIGN_MASK; // |y|
        if yb == EXP_MASK {
            return f64::INFINITY; // -|x| + inf
        }
        let mut acc = Exact::zero();
        place_signed(&mut acc, rb);
        place_signed(&mut acc, yb);
        return round_pack(&acc, 0);
    }
    r
}
