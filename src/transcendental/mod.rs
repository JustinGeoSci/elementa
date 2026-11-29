// src/transcendental/mod.rs

//! Correctly rounded elementary transcendental functions.
//!
//! This tier holds the exponential, logarithmic, circular, and hyperbolic
//! families. Each is computed by Ziv's method: a double-double fast
//! path with a rigorous error bound and an exact rounding test, falling
//! back to a 192-bit accurate path ([`wide`]) proven to within 2⁻¹⁶⁷ when
//! the test is inconclusive. The private spine is shared by every function
//! in the tier: the error-free transformations ([`eft`]), double-double
//! arithmetic ([`dd`]), the accurate-path number ([`wide`]), and the Ziv
//! framework ([`ziv`]). The `empirical` tier's [`atan2`] uses the same
//! spine with a wider accurate-path number of its own ([`wide320`]).
//!
//! The tier may use `primitives` and `algebraic`, never the reverse; a
//! static check enforces it.

pub(crate) mod asinh;
pub(crate) mod atan;
pub(crate) mod atan2;
pub(crate) mod atanh;
pub(crate) mod cosh;
pub(crate) mod dd;
/// The error-free transformations live in the algebraic tier, which
/// `hypot` and `fma` share; this tier reaches them under its old path.
pub(crate) use crate::algebraic::eft;
pub(crate) mod exp;
pub(crate) mod expm1;
pub(crate) mod log;
pub(crate) mod log1p;
pub(crate) mod reduce;
pub(crate) mod sincos;
pub(crate) mod sinh;
pub(crate) mod tables;
pub(crate) mod tan;
pub(crate) mod tanh;
pub(crate) mod wide;
pub(crate) mod wide320;
pub(crate) mod ziv;
