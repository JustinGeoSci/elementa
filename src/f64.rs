// src/f64.rs

//! Functions on IEEE 754 binary64 (`f64`) values.
//!
//! This module is the crate's public surface for `f64`: free functions,
//! re-exported flat from the private tier modules. Function names follow
//! C23; where the Rust standard library uses a different name, the function
//! carries a `#[doc(alias)]` for it.

pub use crate::algebraic::cbrt::cbrt;
pub use crate::algebraic::fma::fma;
pub use crate::algebraic::hypot::hypot;
pub use crate::algebraic::hypot3::{hypot3, hypotn};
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
pub use crate::transcendental::circular::atan::atan;
pub use crate::transcendental::circular::sincos::{cos, sin, sincos};
pub use crate::transcendental::circular::tan::tan;
pub use crate::transcendental::exponential::exp::exp;
pub use crate::transcendental::exponential::exp2::exp2;
pub use crate::transcendental::exponential::exp2m1::exp2m1;
pub use crate::transcendental::exponential::exp10::exp10;
pub use crate::transcendental::exponential::exp10m1::exp10m1;
pub use crate::transcendental::exponential::expm1::expm1;
pub use crate::transcendental::hyperbolic::acosh::acosh;
pub use crate::transcendental::hyperbolic::asinh::asinh;
pub use crate::transcendental::hyperbolic::atanh::atanh;
pub use crate::transcendental::hyperbolic::cosh::cosh;
pub use crate::transcendental::hyperbolic::sinh::sinh;
pub use crate::transcendental::hyperbolic::tanh::tanh;
pub use crate::transcendental::logarithmic::log::log;
pub use crate::transcendental::logarithmic::log1p::log1p;
pub use crate::transcendental::logarithmic::log2::log2;
pub use crate::transcendental::logarithmic::log2p1::log2p1;
pub use crate::transcendental::logarithmic::log10::log10;
pub use crate::transcendental::logarithmic::log10p1::log10p1;

/// Elementary functions without a proof of correct rounding over the whole
/// domain.
///
/// Every function here is correctly rounded on every known hard case and
/// carries an accurate path wide enough that a missed hard case is
/// implausible; that claim is documented as an estimate, never as a proof.
/// Unlike the rest of the crate, a function here may change its returned
/// bits in a patch release, only to correct a misrounding, recorded in the
/// changelog. A function that gains a proof moves to the flat path, and
/// its name here becomes a deprecated alias until the next breaking
/// release.
pub mod empirical {
    pub use crate::algebraic::powers::compoundn::compoundn;
    pub use crate::algebraic::powers::pown::pown;
    pub use crate::algebraic::powers::rootn::rootn;
    pub use crate::transcendental::circular::atan2::atan2;
    pub use crate::transcendental::power::pow::pow;
    pub use crate::transcendental::power::powr::powr;
}
