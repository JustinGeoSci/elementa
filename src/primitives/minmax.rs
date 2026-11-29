// src/primitives/minmax.rs

//! Minimum and maximum: `fmin`, `fmax`, `fminimum`, `fmaximum`, and
//! `clamp` built on `fmin` and `fmax`.
//!
//! All five are exact: every non-NaN result is one of the inputs, returned
//! bit for bit unchanged (signed zeros, subnormals, and infinities alike),
//! and only NaN results are canonicalized. The ordering runs through the
//! total-order key on the bits (`repr::order_key`), never a float
//! comparison, so a signaling NaN can never be quieted or trapped on the
//! way, and the ordering a target compiles cannot differ.
//!
//! # Branch-free selection
//!
//! The four functions decide with integer arithmetic only and select their
//! result with masks, never a branch. Which operand wins depends on the
//! input in a way no branch predictor can learn, so a mispredicted branch
//! would cost more than computing both keys. The keys are compared first,
//! whatever the operands are (a NaN's bits still have a key), and the NaN
//! cases then override that choice: for the number functions a NaN x
//! selects y, a NaN y selects x, and two NaNs select the canonical NaN;
//! for the propagating pair any NaN selects the canonical NaN. NaNs are
//! rare, so the compiler may branch on those tests without cost. The
//! decisions are exactly those of an ordered `if` chain: ties keep
//! x, and −0 sorts below +0.
//!
//! # Why the key settles everything
//!
//! For non-NaN values the key orders numerically with −0 below +0: positive
//! patterns are their own (nonnegative) key, and negative patterns have
//! their low 63 bits order-reversed by the XOR, putting −0 at key −1, just
//! under +0 at key 0, and larger negative magnitudes lower still. The key
//! is injective on bit patterns, so equal keys mean identical bits, and the
//! freedom IEEE §9.6 leaves ("either x or y" for equal operands) changes no
//! result bits in binary64: the one place it could, the two zeros, is
//! exactly where the key already picks a side.
//!
//! The two NaN disciplines differ only in their prelude: the number
//! functions (`fmin`, `fmax`) drop a single NaN and return the other
//! argument, quiet or signaling alike (IEEE §9.6; there are no flags in
//! this crate, so the signaling distinction has no channel to show through);
//! the propagating functions (`fminimum`, `fmaximum`) return the canonical
//! NaN as soon as either argument is any NaN.

use crate::primitives::repr::{CANONICAL_NAN, is_nan, order_key};

// ===========================================================================
// Branch-free selection
// ===========================================================================

/// a if `pick_a`, otherwise b, through a mask rather than a branch.
#[inline]
const fn select(pick_a: bool, a: u64, b: u64) -> u64 {
    let mask = (pick_a as u64).wrapping_neg(); // all ones or all zeros
    (a & mask) | (b & !mask)
}

// ===========================================================================
// The number pair: a lone NaN loses
// ===========================================================================

/// The smaller of two values, treating a single NaN as missing data.
///
/// This is IEEE 754-2019 `minimumNumber` (§9.6, p. 69): if exactly one
/// argument is a NaN (quiet or signaling), the other is returned; two NaNs
/// give the canonical NaN. −0 counts as smaller than +0, so
/// `fmin(0.0, -0.0)` is −0. The C23 `fmin` (N3220 §7.12.12.3; Annex
/// F.10.9.3) permits this and `fminimum_num` (§7.12.12.9; F.10.9.5)
/// requires it, so this function is exactly C23's `fminimum_num` and a
/// conforming `fmin`.
#[inline]
#[must_use]
#[doc(alias = "fminimum_num")]
#[doc(alias = "minimumNumber")]
pub const fn fmin(x: f64, y: f64) -> f64 {
    let (xb, yb) = (x.to_bits(), y.to_bits());
    if is_nan(xb) || is_nan(yb) {
        return fmin_nan(xb, yb); // rare, and the same bits as before
    }
    f64::from_bits(select(order_key(xb) <= order_key(yb), xb, yb)) // ties keep x
}

/// [`fmin`]'s NaN cases, out of the common path: a lone NaN loses, two
/// NaNs give the canonical NaN.
#[cold]
#[inline(never)]
const fn fmin_nan(xb: u64, yb: u64) -> f64 {
    // At least one argument is a NaN. A lone NaN loses to the number: when x
    // is the NaN the select takes y, and when y is the NaN it keeps x. Two
    // NaNs collapse to the canonical quiet NaN.
    let r = select(is_nan(xb), yb, xb); // fmin: a NaN x loses
    f64::from_bits(select(is_nan(xb) & is_nan(yb), CANONICAL_NAN, r)) // fmin: two NaNs
}

/// The larger of two values, treating a single NaN as missing data.
///
/// This is IEEE 754-2019 `maximumNumber` (§9.6, p. 69), with the same NaN
/// discipline as [`fmin`]. +0 counts as larger than −0, so
/// `fmax(-0.0, 0.0)` is +0, the ordering C23's `fmax` footnote calls
/// ideal (N3220 F.10.9.2, footnote 445) and `fmaximum_num` requires
/// (§7.12.12.8; F.10.9.5). The comparison is written out rather than
/// derived from [`fmin`]: the NaN rules are symmetric but the ordering is
/// not.
#[inline]
#[must_use]
#[doc(alias = "fmaximum_num")]
#[doc(alias = "maximumNumber")]
pub const fn fmax(x: f64, y: f64) -> f64 {
    let (xb, yb) = (x.to_bits(), y.to_bits());
    if is_nan(xb) || is_nan(yb) {
        return fmax_nan(xb, yb); // rare, and the same bits as before
    }
    f64::from_bits(select(order_key(xb) >= order_key(yb), xb, yb)) // ties keep x
}

/// [`fmax`]'s NaN cases, out of the common path, as [`fmin_nan`].
#[cold]
#[inline(never)]
const fn fmax_nan(xb: u64, yb: u64) -> f64 {
    // At least one argument is a NaN. A lone NaN loses to the number: when x
    // is the NaN the select takes y, and when y is the NaN it keeps x. Two
    // NaNs collapse to the canonical quiet NaN.
    let r = select(is_nan(xb), yb, xb); // fmax: a NaN x loses
    f64::from_bits(select(is_nan(xb) & is_nan(yb), CANONICAL_NAN, r)) // fmax: two NaNs
}

// ===========================================================================
// The propagating pair: any NaN wins
// ===========================================================================

/// The smaller of two values, propagating NaN.
///
/// This is IEEE 754-2019 `minimum` (§9.6, p. 69): any NaN argument, quiet
/// or signaling, in either position, gives the canonical NaN (the crate's
/// one fixed NaN pattern, rather than the input's). The C23 name
/// is `fminimum` (N3220 §7.12.12.5, p. 271; Annex F.10.9.4), and −0 is
/// smaller than +0 there too.
#[inline]
#[must_use]
#[doc(alias = "minimum")]
pub const fn fminimum(x: f64, y: f64) -> f64 {
    let (xb, yb) = (x.to_bits(), y.to_bits());
    let r = select(order_key(xb) <= order_key(yb), xb, yb); // fminimum: ties keep x
    f64::from_bits(select(is_nan(xb) | is_nan(yb), CANONICAL_NAN, r)) // fminimum: any NaN
}

/// The larger of two values, propagating NaN.
///
/// This is IEEE 754-2019 `maximum` (§9.6, p. 69), with [`fminimum`]'s NaN
/// discipline and +0 larger than −0. The C23 name is `fmaximum` (N3220
/// §7.12.12.4, p. 271; Annex F.10.9.4).
#[inline]
#[must_use]
#[doc(alias = "maximum")]
pub const fn fmaximum(x: f64, y: f64) -> f64 {
    let (xb, yb) = (x.to_bits(), y.to_bits());
    let r = select(order_key(xb) >= order_key(yb), xb, yb); // fmaximum: ties keep x
    f64::from_bits(select(is_nan(xb) | is_nan(yb), CANONICAL_NAN, r)) // fmaximum: any NaN
}

// ===========================================================================
// clamp
// ===========================================================================

/// x restricted to the closed interval [lo, hi], a total function.
///
/// Any NaN argument gives the canonical NaN, and so does an empty interval,
/// lo > hi, where −0 orders below +0 (so `clamp(x, +0, −0)` is NaN).
/// Otherwise the result is `fmin(fmax(x, lo), hi)`: always one of x, lo, and
/// hi, bit for bit, so it is exact, and the same −0 < +0 ordering holds
/// throughout, so `clamp(−0, +0, 1)` is +0 and `clamp(+0, −1, −0)` is −0.
/// The two selections could be done in either order: they differ only when
/// lo > hi, which has already returned NaN.
///
/// It differs from `core`'s `f64::clamp` deliberately: that one panics when
/// lo > hi or a bound is NaN, where this one returns the canonical NaN;
/// it compares numerically, so it returns −0 for `clamp(−0, +0, 1)`, where
/// this one orders the zeros and returns +0; and it returns a NaN x with
/// its payload, where this one canonicalizes it. No standard defines the
/// function; these are the library's own rules.
#[inline]
#[must_use]
pub const fn clamp(x: f64, lo: f64, hi: f64) -> f64 {
    let (xb, lb, hb) = (x.to_bits(), lo.to_bits(), hi.to_bits());
    if is_nan(xb) || is_nan(lb) || is_nan(hb) {
        return f64::from_bits(CANONICAL_NAN);
    }
    if order_key(lb) > order_key(hb) {
        return f64::from_bits(CANONICAL_NAN); // an empty interval, -0 < +0
    }
    fmin(fmax(x, lo), hi)
}
