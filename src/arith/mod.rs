// src/arith/mod.rs

//! The private arithmetic that the algebraic and transcendental tiers
//! share: the error-free transformations ([`eft`]), double-double
//! arithmetic ([`dd`]), the 192-bit accurate-path number ([`wide`]), the
//! 320-bit number of `atan2`'s accurate path ([`wide320`]), and the Ziv
//! framework ([`ziv`]).
//!
//! Nothing here is public. The tier may use `primitives` and nothing
//! else; a static check enforces it.

pub(crate) mod dd;
pub(crate) mod eft;
pub(crate) mod wide;
pub(crate) mod wide320;
pub(crate) mod ziv;
