// src/transcendental/mod.rs

//! Correctly rounded elementary transcendental functions.
//!
//! This tier holds the exponential, logarithmic, circular, hyperbolic, and
//! power families, one module each. Each function is computed by Ziv's method: a double-double fast
//! path with a rigorous error bound and an exact rounding test, falling
//! back to a 192-bit accurate path ([`wide`]) proven to within 2⁻¹⁶⁷ when
//! the test is inconclusive. The private spine is shared by every function
//! in the tier: the error-free transformations ([`eft`]), double-double
//! arithmetic ([`dd`]), the accurate-path number ([`wide`]), and the Ziv
//! framework ([`ziv`]), all in the private `arith` tier. The `empirical`
//! tier's [`atan2`] and [`pow`] use the same spine with a wider
//! accurate-path number of their own ([`wide320`]); [`powr`] is `pow`
//! apart from its special values.
//!
//! [`eft`]: crate::arith::eft
//! [`dd`]: crate::arith::dd
//! [`wide`]: crate::arith::wide
//! [`ziv`]: crate::arith::ziv
//! [`wide320`]: crate::arith::wide320
//! [`atan2`]: circular::atan2
//! [`pow`]: power::pow
//! [`powr`]: power::powr
//!
//! The tier may use `primitives`, the private `arith` tier, and
//! `algebraic`, never the reverse; a static check enforces it.

pub(crate) mod circular;
pub(crate) mod exponential;
pub(crate) mod hyperbolic;
pub(crate) mod logarithmic;
pub(crate) mod power;
