// src/f64.rs

//! Functions on IEEE 754 binary64 (`f64`) values.
//!
//! This module is the crate's public surface for `f64`: free functions,
//! re-exported flat from the private tier modules. Function names follow
//! C23; where the Rust standard library uses a different name, the function
//! carries a `#[doc(alias)]` for it.

pub use crate::algebraic::sqrt::sqrt;
pub use crate::primitives::bits::{
    copysign, frexp, ilogb, ldexp, logb, next_down, next_up, nextafter, scalbn, ulp,
};
pub use crate::primitives::minmax::{fmax, fmaximum, fmin, fminimum};
pub use crate::primitives::rem::{fmod, remainder, remquo};
pub use crate::primitives::round::{ceil, floor, round, roundeven, trunc};
