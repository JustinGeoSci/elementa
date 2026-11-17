// src/algebraic/hypot.rs

//! The Euclidean norms `hypot`, `hypot3` and `hypotn`: √(Σxᵢ²), correctly
//! rounded, all computed by one engine with one proof.
//!
//! # The argument for correct rounding
//!
//! The special values are decided from bits alone, following IEEE 754-2019
//! §9.2.1 (p. 62) and its extension to more terms: an infinite operand
//! gives +∞ even when another is NaN, so `hypot(±∞, NaN)` is +∞; any
//! remaining NaN gives the canonical NaN. The engine below states how.
//!
//! For finite operands, each square is formed exactly in integers — a raw
//! significand is below 2^53, so its square is below 2^106 — and placed in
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
//! squared is (2a + 1)²/4 of that unit — not an integer — so no test
//! should go looking for one.
//!
//! Zeros need no special path: `hypot(±0, ±0)` accumulates nothing and
//! the extraction returns +0, and `hypot(x, ±0)` is √(x²) = |x| exactly.

use crate::algebraic::root::sqrt_of_acc;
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
// The engine: one code path and one proof for hypot, hypot3 and hypotn
// ===========================================================================

/// The correctly rounded √(Σxᵢ²) of a slice, with the special-value rules
/// of all three public functions.
///
/// - **Every square is exact** and placed exactly (see `add_square`).
/// - **The accumulator cannot overflow for any slice.** A slice occupies at
///   most `isize::MAX` bytes, so it holds fewer than 2^60 `f64`s; each
///   square is below 2^2048, so the sum is below 2^2108 — 4,256 bits at the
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
/// - **Special values:** an infinity returns +∞ at once — it wins over
///   everything, a NaN included, so returning early is exact. A NaN only
///   sets a flag, so an infinity later in the slice still wins. All zeros
///   and the empty slice leave the sum at zero, which `sqrt_of_acc`
///   returns as +0. A single element gives √(M²·4^e) = M·2^e = |x|
///   exactly.
/// - **No panic:** the loop indexes only with `i < xs.len()`.
const fn hypot_engine(xs: &[f64]) -> f64 {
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
pub const fn hypot(x: f64, y: f64) -> f64 {
    hypot_engine(&[x, y])
}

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
#[must_use]
pub const fn hypot3(x: f64, y: f64, z: f64) -> f64 {
    hypot_engine(&[x, y, z])
}

/// The Euclidean norm of a slice, √(Σxᵢ²), correctly rounded, never
/// negative, for any length.
///
/// Every square is accumulated exactly — no term is ever lost, however
/// small — and the root is rounded once, to nearest with ties to even. Any
/// infinite element gives +∞, even when another element is NaN and
/// wherever it sits in the slice; otherwise any NaN gives the canonical
/// NaN. An empty slice or a slice of zeros gives +0, and a single element
/// gives its absolute value exactly. The result does not depend on the
/// order or the signs of the elements, and it agrees bit for bit with
/// `hypot` and `hypot3` on two and three elements.
#[must_use]
pub const fn hypotn(xs: &[f64]) -> f64 {
    hypot_engine(xs)
}
