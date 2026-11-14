// src/primitives/minmax.rs

//! Minimum and maximum: `fmin`, `fmax`, `fminimum`, `fmaximum`.
//!
//! All four are exact: every non-NaN result is one of the inputs, returned
//! bit for bit unchanged — signed zeros, subnormals and infinities alike —
//! and only NaN results are canonicalized. The ordering runs through the
//! total-order key on the bits (`repr::order_key`), never a float
//! comparison, so a signaling NaN can never be quieted or trapped on the
//! way, and the ordering a target compiles cannot differ.
//!
//! # Why the key settles everything
//!
//! For non-NaN values the key orders numerically with −0 below +0: positive
//! patterns are their own (nonnegative) key, and negative patterns have
//! their low 63 bits order-reversed by the XOR, putting −0 at key −1, just
//! under +0 at key 0, and larger negative magnitudes lower still. The key
//! is injective on bit patterns, so equal keys mean identical bits, and the
//! freedom IEEE §9.6 leaves ("either x or y" for equal operands) changes no
//! result bits in binary64 — the one place it could, the two zeros, is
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
// The number pair: a lone NaN loses
// ===========================================================================

/// The smaller of two values, treating a single NaN as missing data.
///
/// This is IEEE 754-2019 `minimumNumber` (§9.6, p. 69): if exactly one
/// argument is a NaN — quiet or signaling — the other is returned; two NaNs
/// give the canonical NaN. −0 counts as smaller than +0, so
/// `fmin(0.0, -0.0)` is −0. The C23 `fmin` (N3220 §7.12.12.3; Annex
/// F.10.9.3) permits this and `fminimum_num` (§7.12.12.9; F.10.9.5)
/// requires it, so this function is exactly C23's `fminimum_num` and a
/// conforming `fmin`.
#[must_use]
#[doc(alias = "fminimum_num")]
#[doc(alias = "minimumNumber")]
pub const fn fmin(x: f64, y: f64) -> f64 {
    let xb = x.to_bits();
    let yb = y.to_bits();
    match (is_nan(xb), is_nan(yb)) {
        (true, true) => f64::from_bits(CANONICAL_NAN),
        (true, false) => y,
        (false, true) => x,
        (false, false) => {
            if order_key(xb) <= order_key(yb) {
                x
            } else {
                y
            }
        }
    }
}

/// The larger of two values, treating a single NaN as missing data.
///
/// This is IEEE 754-2019 `maximumNumber` (§9.6, p. 69), with the same NaN
/// discipline as [`fmin`]. +0 counts as larger than −0, so
/// `fmax(-0.0, 0.0)` is +0 — the ordering C23's `fmax` footnote calls
/// ideal (N3220 F.10.9.2, footnote 445) and `fmaximum_num` requires
/// (§7.12.12.8; F.10.9.5). The comparison is written out rather than
/// derived from [`fmin`]: the NaN rules are symmetric but the ordering is
/// not.
#[must_use]
#[doc(alias = "fmaximum_num")]
#[doc(alias = "maximumNumber")]
pub const fn fmax(x: f64, y: f64) -> f64 {
    let xb = x.to_bits();
    let yb = y.to_bits();
    match (is_nan(xb), is_nan(yb)) {
        (true, true) => f64::from_bits(CANONICAL_NAN),
        (true, false) => y,
        (false, true) => x,
        (false, false) => {
            if order_key(xb) >= order_key(yb) {
                x
            } else {
                y
            }
        }
    }
}

// ===========================================================================
// The propagating pair: any NaN wins
// ===========================================================================

/// The smaller of two values, propagating NaN.
///
/// This is IEEE 754-2019 `minimum` (§9.6, p. 69): any NaN argument — quiet
/// or signaling, either position — gives the canonical NaN (the crate's
/// one fixed NaN pattern, rather than the input's). The C23 name
/// is `fminimum` (N3220 §7.12.12.5, p. 271; Annex F.10.9.4), and −0 is
/// smaller than +0 there too.
#[must_use]
#[doc(alias = "minimum")]
pub const fn fminimum(x: f64, y: f64) -> f64 {
    let xb = x.to_bits();
    let yb = y.to_bits();
    if is_nan(xb) || is_nan(yb) {
        return f64::from_bits(CANONICAL_NAN);
    }
    if order_key(xb) <= order_key(yb) { x } else { y }
}

/// The larger of two values, propagating NaN.
///
/// This is IEEE 754-2019 `maximum` (§9.6, p. 69), with [`fminimum`]'s NaN
/// discipline and +0 larger than −0. The C23 name is `fmaximum` (N3220
/// §7.12.12.4, p. 271; Annex F.10.9.4).
#[must_use]
#[doc(alias = "maximum")]
pub const fn fmaximum(x: f64, y: f64) -> f64 {
    let xb = x.to_bits();
    let yb = y.to_bits();
    if is_nan(xb) || is_nan(yb) {
        return f64::from_bits(CANONICAL_NAN);
    }
    if order_key(xb) >= order_key(yb) { x } else { y }
}
