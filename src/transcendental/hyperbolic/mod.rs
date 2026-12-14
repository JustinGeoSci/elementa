// src/transcendental/hyperbolic/mod.rs

//! The hyperbolic family: `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, and
//! `atanh`, built on the exponential and logarithmic kernels, with their
//! tables.
//!
//! The `*_tables.rs` files are generated constant tables. Each is written by
//! a generator that cites its equations, and regenerating it must reproduce
//! the committed file byte for byte; none is edited by hand.

pub(crate) mod acosh;
pub(crate) mod acosh_tables;
pub(crate) mod asinh;
pub(crate) mod asinh_atanh_tables;
pub(crate) mod atanh;
pub(crate) mod cosh;
pub(crate) mod hyperbolic_tables;
pub(crate) mod sinh;
pub(crate) mod tanh;
pub(crate) mod tanh_tables;
