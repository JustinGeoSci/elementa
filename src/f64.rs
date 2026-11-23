// src/f64.rs

//! Functions on IEEE 754 binary64 (`f64`) values.
//!
//! This module is the crate's public surface for `f64`: free functions,
//! re-exported flat from the private tier modules. Function names follow
//! C23; where the Rust standard library uses a different name, the function
//! carries a `#[doc(alias)]` for it.

pub use crate::algebraic::cbrt::cbrt;
pub use crate::algebraic::fma::fma;
pub use crate::algebraic::hypot::{hypot, hypot3, hypotn};
pub use crate::algebraic::midpoint::midpoint;
pub use crate::algebraic::rsqrt::rsqrt;
pub use crate::algebraic::sqrt::sqrt;
pub use crate::primitives::bits::{
    copysign, fabs, frexp, ilogb, ldexp, logb, next_down, next_up, nextafter, scalbn, signum, ulp,
};
pub use crate::primitives::fdim::fdim;
pub use crate::primitives::minmax::{clamp, fmax, fmaximum, fmin, fminimum};
pub use crate::primitives::rem::{fmod, rem_euclid, remainder, remquo};
pub use crate::primitives::round::{ceil, floor, round, roundeven, trunc};
pub use crate::transcendental::asinh::asinh;
pub use crate::transcendental::atanh::atanh;
pub use crate::transcendental::cosh::cosh;
pub use crate::transcendental::exp::exp;
pub use crate::transcendental::expm1::expm1;
pub use crate::transcendental::log::log;
pub use crate::transcendental::log1p::log1p;
pub use crate::transcendental::sinh::sinh;
pub use crate::transcendental::tanh::tanh;
